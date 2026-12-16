#!/usr/bin/env perl

use strict;
use warnings;
use Getopt::Long;
use Pod::Usage;
use AGAT::AGAT;

start_script();
my $header = get_agat_header();
# -------------------------------- LOAD OPTIONS --------------------------------
my $mfannot_file;
my $gff_file;
my %startend_hash;     # Stores start and end positions of each feature reported
my %sorted_hash;
my %hash_uniqID;
my %filtered_result;
my %feature_meta;     # Attributes attached to MFannot feature boundaries
my $omniscient={}; #Hash where all the features will be saved
my $hashID={}; # ex %miscCount;# Hash to store any counter.

# OPTION MANAGEMENT: partition @ARGV into shared vs script options via library
my ($shared_argv, $script_argv) = split_argv_shared_vs_script(\@ARGV);

# Parse script-specific options from its own list
my $script_parser = Getopt::Long::Parser->new;
$script_parser->configure('bundling','no_auto_abbrev');
if ( !$script_parser->getoptionsfromarray(
				$script_argv,
				'mfannot|m|i=s'  => \$mfannot_file,
				'o|out|output=s' => \$gff_file,
				'h|help'         => sub { pod2usage( -exitstatus=>0, -verbose=>99, -message => "$header\n" ); },
				'man'            => sub { pod2usage(-exitstatus=>0, -verbose=>2); }
			))
{
    pod2usage( { -message => "Failed to parse command line.\n",
                 -verbose => 1,
                 -exitval => 1 } );
}
if ( ! (defined($mfannot_file)) ){
    pod2usage( {
           -message => "$header\nAt least 1 parameter is mandatory:\nInput mfannot file (--mfannot).\n\n",
           -verbose => 0,
           -exitval => 1 } );
}
# Parse shared options without pass_through for strong type errors. CPU and config are handled there.
my ($shared_opts) = parse_shared_options($shared_argv);

# --- Load config file into global CONFIG ---
initialize_agat({config_file_in => ( $shared_opts->{config} ), input => $mfannot_file, shared_opts => $shared_opts });

# ------------------------------------------------------------------------------

## Manage output file
my $gffout = prepare_gffout( $gff_file );

## MAIN ##############################################################
read_mfannot($mfannot_file);

handle_records();

my ($hash_omniscient) = slurp_gff3_file_JD({ input => $omniscient });

print_omniscient( {omniscient => $hash_omniscient, output => $gffout} );

# --- final messages ---
end_script();

## SUBROUTINES #######################################################

# Decode the feature hierarchy encoded by modern MFannot masterfiles.  In
# particular, an intron-encoded ORF (e.g. nad1-I1-orf149) is an ORF, not a
# second intron of nad1.
sub classify_mfannot_feature {
    my ($raw_name) = @_;

    if ($raw_name =~ /^(.*)-(I\d+)-(orf[^-]+)$/i) {
        return {
            name        => $3,
            type        => 'mfannot_orf',
            host_gene   => $1,
            host_intron => $2,
        };
    }
    if ($raw_name =~ /^(.*)-E\d+$/i) {
        return { name => $1, type => 'exon' };
    }
    if ($raw_name =~ /^(.*)-I\d+$/i) {
        return { name => $1, type => 'intron' };
    }
    if ($raw_name =~ /^(?:trn|trna)/i) {
        return { name => $raw_name, type => 'tRNA' };
    }
    if ($raw_name =~ /^(?:rnl|rns)$/i) {
        return { name => $raw_name, type => 'rRNA' };
    }
	if ($raw_name =~ /^Sig-/i) {
		return { name => $raw_name, type => 'mfannot_signal' };
	}
	if ($raw_name =~ /^RNA$/i) {
		return { name => $raw_name, type => 'mfannot_rna' };
	}
    if ($raw_name =~ /^orf/i) {
        return { name => $raw_name, type => 'mfannot_orf' };
    }

    return { name => $raw_name, type => 'mRNA' };
}

# A marker is placed between sequence lines.  MFannot's arrows point in the
# feature direction, so the coordinate represented by a marker depends on
# both the arrow and whether it denotes a start or end boundary.
sub mfannot_boundary_coordinate {
    my ($direction, $boundary, $current_pos, $sequence_seen) = @_;

	return $current_pos + 1
		if ($current_pos != 1 || $sequence_seen)
		&& (($direction eq '==>' && ($boundary eq 'start' || $boundary eq 'point'))
		|| ($direction eq '<==' && $boundary eq 'end'));

    return $current_pos;
}

sub mfannot_boundary_attributes {
    my ($tail, $parsed) = @_;
    my %attributes;

    if ($tail =~ m{/note=([^;]+)}i) {
        my $note = $1;
        $note =~ s/\s+$//;
        $attributes{'Note'} = $note;
    }
    if ($tail =~ /evalue\s*[:=]\s*([^\s,;]+)/i) {
        $attributes{'evalue'} = $1;
    }
    if ($tail =~ /HMM match:\s*([0-9]+-[0-9]+)/i) {
        $attributes{'hmm_match'} = $1;
    }
	if ($tail =~ m{/group\s*=\s*([^\s;]+)}i) {
		$attributes{'group'} = $1;
	}
    $attributes{'host_gene'} = $parsed->{'host_gene'} if $parsed->{'host_gene'};
    $attributes{'host_intron'} = $parsed->{'host_intron'} if $parsed->{'host_intron'};

    return \%attributes;
}

sub detect_modern_mfannot {
	my ($mfannot_file) = @_;
	my $versioned_format;
	my $has_modern_marker = 0;

	open my $input, '<', $mfannot_file or die "$!\n";
	while (my $line = <$input>) {
		if (!defined $versioned_format
			&& $line =~ /^;;\s+(?:Masterfile modified automatically by mfannot\s+)?version\s+v?(\d+)\.(\d+)/i) {
			$versioned_format = ($1 > 1 || ($1 == 1 && $2 >= 37)) ? 1 : 0;
		}
		if ($line =~ /^;+\s+G-\S+\s+(?:<==|==>)\s+(?:start|end);;\s*mfannot:/i) {
			$has_modern_marker = 1;
		}
	}
	close $input;

	return defined $versioned_format ? $versioned_format : $has_modern_marker;
}

sub read_mfannot {
    my $current_contig;         # Track the current contig
    my $current_genetic_code;   # Track current genetic code
    my $current_pos=1;          # Track current position
	my $sequence_seen=0;
    my $writeflag=0;
	my $previousDirection=undef;
	my $previousStartEnd=undef;;
	my $previousIntron=undef;
	my $previousRnl=undef;
	my $previousRns=undef;
	my $previousRnlDirection=undef;
	my $previousRnsDirection=undef;
	my $position=0;
	my $modern_mfannot = detect_modern_mfannot($_[0]);

    open(INPUT, "<", "$_[0]") or die ("$!\n");
    # Open Mfannot file for reading
    while (<INPUT>) {
        chomp;
		#print "reading $_  ++\n";
		if ($_ =~ /^;+\s+G-(?!Sig-)\w/i
			|| (!$modern_mfannot && $_ =~ /^;+\s+rn[ls]\s+(?:<==|==>)\s+;;/i)) {
			for my $pending ([$previousIntron, 'group_II_intron', undef],
			                 [$previousRns, 'rRNA', $previousRnsDirection],
			                 [$previousRnl, 'rRNA', $previousRnlDirection]) {
				my ($name, $type, $direction) = @$pending;
				next unless defined $name;
				my $ends = $startend_hash{$current_contig}{$name}{$type}{'end'};
				my $index = defined $ends ? scalar keys %$ends : 0;
				my $end_coordinate = $type eq 'rRNA' && defined $direction
					? mfannot_boundary_coordinate($direction, 'end', $current_pos, $sequence_seen)
					: $current_pos;
				$startend_hash{$current_contig}{$name}{$type}{'end'}{$index} = $end_coordinate;
				dual_print2 "Feature $name already defined. Please manually verify in $mfannot_file\n"
					if $index;
			}
			($previousIntron, $previousRns, $previousRnl) = (undef, undef, undef);
			($previousRnsDirection, $previousRnlDirection) = (undef, undef);
		}
        if ($_ =~ /^>(.*) gc=(\d+)/) {
            # If a header line, update the current contig and genetic code
            ($current_contig, $current_genetic_code) = ($1, $2);
            $current_pos=1; # Reset the position counter
			$sequence_seen=0;
			if (! exists_keys($omniscient,("other","header")) ){
				push @{$omniscient->{"other"}{"header"}}, "##transl_table=".$current_genetic_code;
			}
		}
        elsif ($_ =~ /^\s*(\d+)\s+([ATCGatcgNn!]+)/) {
			dual_print2 "DNA sequence line\n";
            # If line is a numbered sequence line
            my ($pos_begin,$seqline) = ($1, $2);   # Sequence position
            $seqline =~ s/!//g;
            $current_pos = length($seqline) + $pos_begin - 1;
			$sequence_seen=1;
        }
		elsif (($modern_mfannot
			|| $_ =~ /^;+\s+G-(?:orf[^-\s]*|.*-I\d+-orf[^-\s]+|rnl|rns|RNA|Sig-\S*)\s+/i
			|| $_ =~ /^;+\s+G-\S+\s+(?:<==|==>)\s+point\b/i)
			&& $_ =~ /^;+\s+G-(\S+)\s+(<==|==>)\s+(start|end|point)\b(.*)$/) {
			# Modern online MFannot appends annotations directly to the boundary
			# token (e.g. "start;; mfannot: ...").  Do not split on whitespace:
			# that turns the token into "start;;" and drops tRNAs.
			my ($raw_name, $direction, $boundary, $tail) = ($1, $2, $3, $4);
			my $parsed = classify_mfannot_feature($raw_name);
			$parsed->{'type'} = 'mfannot_point'
				if $boundary eq 'point' && $parsed->{'type'} ne 'mfannot_signal';
			my $name = $parsed->{'name'};
			my $type = $parsed->{'type'};
			my $coordinate = mfannot_boundary_coordinate(
				$direction, $boundary, $current_pos, $sequence_seen
			);

			my $index = 0;
			if ($boundary eq 'point') {
				my $starts = $startend_hash{$current_contig}{$name}{$type}{'start'};
				$index = defined $starts ? scalar keys %$starts : 0;
				$startend_hash{$current_contig}{$name}{$type}{'start'}{$index} = $coordinate;
				$startend_hash{$current_contig}{$name}{$type}{'end'}{$index} = $coordinate;
			}
			elsif (defined $startend_hash{$current_contig}{$name}{$type}{$boundary}) {
				$index = scalar keys %{
					$startend_hash{$current_contig}{$name}{$type}{$boundary}
				};
				$startend_hash{$current_contig}{$name}{$type}{$boundary}{$index}
					= $coordinate;
			}
			else {
				$startend_hash{$current_contig}{$name}{$type}{$boundary}{0}
					= $coordinate;
			}

			# MFannot reports descriptive information on either boundary.  Keep
			# the first non-empty values for the record, indexed by its start.
			my $attributes = mfannot_boundary_attributes($tail, $parsed);
			$attributes->{'mfannot_operator'} = 'point' if $boundary eq 'point';
			my $meta_index = ($boundary eq 'start' || $boundary eq 'point') ? $index : 0;
			foreach my $key (keys %{$attributes}) {
				if (!defined $feature_meta{$current_contig}{$name}{$type}{$meta_index}{$key}) {
					$feature_meta{$current_contig}{$name}{$type}{$meta_index}{$key}
						= $attributes->{$key};
				}
			}
		}
		elsif ( ($_ =~ /^;+\s+G-(\w.*)/) or ($_ =~ /^;; mfannot:\s+(\/group=.*)/) or ($_ =~ /^;; mfannot:$/) or ( !$modern_mfannot && ($_ =~ /^;+\s+(rnl\s+(?:<==|==>)\s+;;.*|rns\s+(?:<==|==>)\s+;;.*)/i) ) ){
			dual_print2 "Feature line\n";
			if ( ($_ =~ /^;+\s+G-(\w.*)/) or ($_ =~ /^;+\s+(rnl\s+(?:<==|==>)\s+;;.*|rns\s+(?:<==|==>)\s+;;.*)/i) ){

				# If line is a feature boundary, save that information
				my @splitline = split /\s/, $1;
				my $current_name = $splitline[0];
				my $current_direction = $splitline[1];
				my $current_startend = $splitline[2];
				my $type = undef;

				# --- NOT PREVIOUSLY DEFINED ---

				# --- RNL RNS lines ---
				if( $current_startend eq ";;"){ #rns rnl cases

					if( $current_name eq "rnl"){	
						if ($previousRnl){
							if (defined $startend_hash{$current_contig}{$previousRnl}{"rRNA"}{"end"}{0}) {
									my $i = keys %{$startend_hash{$current_contig}{$previousRnl}{"rRNA"}{"end"}};
									$startend_hash{$current_contig}{$previousRnl}{"rRNA"}{"end"}{$i} = mfannot_boundary_coordinate($previousRnlDirection, 'end', $current_pos, $sequence_seen);
									dual_print2 "Feature ". $previousRnl. " already defined. Please manually verify in $mfannot_file\n";
							}
								else { $startend_hash{$current_contig}{$previousRnl}{"rRNA"}{"end"}{0} = mfannot_boundary_coordinate($previousRnlDirection, 'end', $current_pos, $sequence_seen); }
							$previousRnl = undef;
							$previousRnlDirection = undef;
							next;
						}

						my $start_coordinate = mfannot_boundary_coordinate($current_direction, 'start', $current_pos, $sequence_seen);
						if (defined $startend_hash{$current_contig}{$current_name}{"rRNA"}{"start"}{0} ) {
								my $i = keys %{$startend_hash{$current_contig}{$current_name}{"rRNA"}{"start"}};
								$startend_hash{$current_contig}{$current_name}{"rRNA"}{"start"}{$i} = $start_coordinate;
								dual_print2 "Feature ". $current_name. " already defined. Please manually verify in $mfannot_file\n";
						}
						else { $startend_hash{$current_contig}{$current_name}{"rRNA"}{"start"}{0} = $start_coordinate; }
						$previousRnl=$current_name;
						$previousRnlDirection=$current_direction;
					}

					if( $current_name eq "rns"){
						if ($previousRns){
							if (defined $startend_hash{$current_contig}{$previousRns}{"rRNA"}{"end"}{0}) {
									my $i = keys %{$startend_hash{$current_contig}{$previousRns}{"rRNA"}{"end"}};
									$startend_hash{$current_contig}{$previousRns}{"rRNA"}{"end"}{$i} = mfannot_boundary_coordinate($previousRnsDirection, 'end', $current_pos, $sequence_seen);
									dual_print2 "Feature ". $previousRns. " already defined. Please manually verify in $mfannot_file\n";
							}
								else { $startend_hash{$current_contig}{$previousRns}{"rRNA"}{"end"}{0} = mfannot_boundary_coordinate($previousRnsDirection, 'end', $current_pos, $sequence_seen); }
							$previousRns = undef;
							$previousRnsDirection = undef;
							next;
						}

						my $start_coordinate = mfannot_boundary_coordinate($current_direction, 'start', $current_pos, $sequence_seen);
						if (defined $startend_hash{$current_contig}{$current_name}{"rRNA"}{"start"}{0} ) {
								my $i = keys %{$startend_hash{$current_contig}{$current_name}{"rRNA"}{"start"}};
								$startend_hash{$current_contig}{$current_name}{"rRNA"}{"start"}{$i} = $start_coordinate;
								dual_print2 "Feature ". $current_name. " already defined. Please manually verify in $mfannot_file\n";
						}
						else { $startend_hash{$current_contig}{$current_name}{"rRNA"}{"start"}{0} = $start_coordinate; }
						$previousRns=$current_name;
						$previousRnsDirection=$current_direction;
					}

				}

				#  --- GENE lines ----

				elsif ( ( $current_direction eq "<==" or $current_direction eq "==>" )  && ( $current_startend eq "end" or $current_startend eq "start" ) ) {
					
					# Try to better define name and detect type of the feature
					my @split_current_name = split /-/, $current_name;
					# More than one element in the array
					if ($#split_current_name > 0){
						if ($split_current_name[1] =~ /^I/){ $type="intron";}
						elsif ($split_current_name[1] =~ /^E/){ $type="exon";}
						$current_name=$split_current_name[0]; # remove the -I or -E from the genename
					}
					elsif ($current_name =~ /^orf/){ $type="orf";}
					elsif ($current_name =~ /^trn/){ $type="tRNA";}
					else { $type="mRNA";}


					
					if ($current_direction eq "<==" && $current_startend eq "start" ) {

						if (defined $startend_hash{$current_contig}{$current_name}{$type}{"start"}) {
							
							if ($previousDirection eq $current_direction and $previousStartEnd eq $current_startend){ #keep the first key and the second value
								my $i = keys %{$startend_hash{$current_contig}{$current_name}{$type}{"start"}};
								$startend_hash{$current_contig}{$current_name}{$type}{"start"}{$i-1} = $current_pos;
								dual_print2 "11 - Feature ". $current_name. " already defined. Please manually verify in $mfannot_file\n";
								next;
							}

							my $i = keys %{$startend_hash{$current_contig}{$current_name}{$type}{"start"}};
							$startend_hash{$current_contig}{$current_name}{$type}{"start"}{$i} = $current_pos;
							dual_print2 "1 - Feature ". $current_name. " already defined. Please manually verify in $mfannot_file\n";
						}
						else { $startend_hash{$current_contig}{$current_name}{$type}{"start"}{0} = $current_pos; }
					}
					elsif ($current_direction eq "==>" && $current_startend eq "end" ) {

						if (defined $startend_hash{$current_contig}{$current_name}{$type}{"end"}{0}) {

							if ($previousDirection eq $current_direction and $previousStartEnd eq $current_startend){ #keep the first key and the second value
								my $i = keys %{$startend_hash{$current_contig}{$current_name}{$type}{"end"}};
								$startend_hash{$current_contig}{$current_name}{$type}{"end"}{$i-1} = $current_pos;
								dual_print2 "22 - Feature ". $current_name. " already defined. Please manually verify in $mfannot_file\n";
								next;
							}

							my $i = keys %{$startend_hash{$current_contig}{$current_name}{$type}{"end"}};
							$startend_hash{$current_contig}{$current_name}{$type}{"end"}{$i} = $current_pos;
							dual_print2 "2 - Feature ". $current_name. " already defined. Please manually verify in $mfannot_file\n";
						}
						else { $startend_hash{$current_contig}{$current_name}{$type}{"end"}{0} = $current_pos; }

					}
					elsif ($current_direction eq "==>" && $current_startend eq "start") {
						my $value = mfannot_boundary_coordinate(
							$current_direction, $current_startend, $current_pos, $sequence_seen
						);
						if (defined $startend_hash{$current_contig}{$current_name}{$type}{"start"}{0}) {

							if ($previousDirection eq $current_direction and $previousStartEnd eq $current_startend){
								dual_print2 "3 - Feature ". $current_name. " already defined. Please manually verify in $mfannot_file\n";
								next;
							} #keep the first key and the first value

							my $i = keys %{$startend_hash{$current_contig}{$current_name}{$type}{"start"}};
							$startend_hash{$current_contig}{$current_name}{$type}{"start"}{$i} = $value;
							dual_print2 "3 - Feature ". $current_name. " already defined. Please manually verify in $mfannot_file\n";
						}
						else { $startend_hash{$current_contig}{$current_name}{$type}{"start"}{0} = $value; }
					}
					elsif ($current_direction eq "<==" && $current_startend eq "end") {
						my $value = mfannot_boundary_coordinate(
							$current_direction, $current_startend, $current_pos, $sequence_seen
						);
						if (defined $startend_hash{$current_contig}{$current_name}{$type}{"end"}{0}) {

							if ($previousDirection eq $current_direction and $previousStartEnd eq $current_startend){
							dual_print2 "44 - Feature ". $current_name. " already defined. Please manually verify in $mfannot_file\n";
							next;
							} #keep the first key and the first val

							my $i = keys %{$startend_hash{$current_contig}{$current_name}{$type}{"end"}};
							$startend_hash{$current_contig}{$current_name}{$type}{"end"}{$i} = $value;
							dual_print2 "4 - Feature ". $current_name. " already defined. Please manually verify in $mfannot_file\n";
						}
						else { $startend_hash{$current_contig}{$current_name}{$type}{"end"}{0} = $value; }
					}
				}
				# --- COMBINATION UNKNOW ---
				else { 
					print STDERR "Exception to possible combination of feature boundaries and directions: $_ \n"; 
				}

				$previousDirection=$current_direction;
				$previousStartEnd=$current_startend;
			}

			# --- INTRON lines ---
			if ($_ =~ /^;; mfannot:\s+\/(group=.*)/) {
				my $type = "group_II_intron";

				if ($previousIntron){
					if (defined $startend_hash{$current_contig}{$previousIntron}{$type}{"end"}{0}) {
							my $i = keys %{$startend_hash{$current_contig}{$previousIntron}{$type}{"end"}};
							$startend_hash{$current_contig}{$previousIntron}{$type}{"end"}{$i} = $current_pos;
							dual_print2 "Feature ". $previousIntron. " already defined. Please manually verify in $mfannot_file\n";
					}
					else { 
						$startend_hash{$current_contig}{$previousIntron}{$type}{"end"}{0} = $current_pos; 
					}
					$previousIntron = undef;
					next;
				}

				if (defined $startend_hash{$current_contig}{$1}{$type}{"start"}{0} ) {
						my $i = keys %{$startend_hash{$current_contig}{$1}{$type}{"start"}};
						$startend_hash{$current_contig}{$1}{$type}{"start"}{$i} = $current_pos + 1;
						dual_print2 "Feature ".$1. " already defined. Please manually verify in $mfannot_file\n";
				}
				else { 
					$startend_hash{$current_contig}{$1}{$type}{"start"}{0} = $current_pos + 1;
				}
				$previousIntron=$1;
			}
			elsif ($_ =~ /^;; mfannot:$/) {
				my $type = "group_II_intron";
				if ($previousIntron){
					if (defined $startend_hash{$current_contig}{$previousIntron}{$type}{"end"}{0}) {
							my $i = keys %{$startend_hash{$current_contig}{$previousIntron}{$type}{"end"}};
							$startend_hash{$current_contig}{$previousIntron}{$type}{"end"}{$i} = $current_pos;
							dual_print2 "Feature ". $previousIntron. " already defined. Please manually verify in $mfannot_file\n";
					}
					else { 
						$startend_hash{$current_contig}{$previousIntron}{$type}{"end"}{0} = $current_pos; 
					}
					$previousIntron = undef;
					next;
				}
			}
		}
	}
	close(INPUT);
}

# Gene have exon defined and global feature which we define as mRNA
# tRNA have single exon defined and global feature which we define as level2 tRNA
# orf are single exon feature defined as level2 orf
sub handle_records {

	my $gene_uniqid=0;
	foreach my $contig (sort keys %startend_hash){
		foreach my $name (sort keys %{$startend_hash{$contig}} ){

			my $gene_name = $name;
			if ($name =~ /(_[0-9]+)/) {
				my @splitline = split /_/, $name;
				$gene_name = $splitline[0];
			}

			foreach my $type ( sort keys %{$startend_hash{$contig}{$name}} ){

				# for each subfeature e.g. exon 0,1,2
				foreach my $nb ( sort keys %{$startend_hash{$contig}{$name}{$type}{'start'}} ){
					#get the start and end of the feature
					my $start = $startend_hash{$contig}{$name}{$type}{'start'}{$nb};
					my $end = $startend_hash{$contig}{$name}{$type}{'end'}{$nb};
					unless (defined $start && defined $end) {
						warn "Skipping incomplete MFannot feature $name ($type) on $contig\n";
						next;
					}
					# get the strand
					my $featuredir = "+";
					if ( $start > $end) {
							$featuredir = "-";
							my $tmpstart=$start;
							$start = $end;
							$end = $tmpstart;
					}

					if ($type eq 'mfannot_signal' || $type eq 'mfannot_point' || $type eq 'mfannot_rna') {
						my $feature_type = $type eq 'mfannot_rna' ? 'RNA' : 'region';
						my $id = $feature_type.'_'.$name;
						if (! exists_keys($hashID, ($id))) {
							$hashID->{$id}++;
						}
						else {
							$id = $id."_".$hashID->{$id};
							$hashID->{$id}++;
						}
						my %tags = (
							'ID' => $id,
							'Name' => $name,
							'locus_tag' => $name,
							'mfannot_feature_type' => $type eq 'mfannot_signal' ? 'signal'
								: $type eq 'mfannot_point' ? 'point' : 'RNA',
						);
						if (exists $feature_meta{$contig}{$name}{$type}{$nb}) {
							foreach my $key (keys %{$feature_meta{$contig}{$name}{$type}{$nb}}) {
								$tags{$key} = $feature_meta{$contig}{$name}{$type}{$nb}{$key};
							}
						}
						my $feature = AGAT::SeqFeatureLite->new(
							-seq_id => $contig, -source_tag => 'AGAT', -primary_tag => $feature_type,
							-start => $start, -end => $end, -phase => '.', -strand => $featuredir,
							-tag => \%tags
						);
						$omniscient->{'level1'}{$feature_type}{lc($id)} = $feature;
						next;
					}

					# Model protein-coding MFannot ORFs with standard GFF3/SOFA
					# records rather than the non-standard "orf" feature type.
					if ($type eq 'mfannot_orf') {
						my %common_tags = ('Name' => $gene_name, 'locus_tag' => $name);
						if (exists $feature_meta{$contig}{$name}{$type}{$nb}) {
							foreach my $key (keys %{$feature_meta{$contig}{$name}{$type}{$nb}}) {
								$common_tags{$key} = $feature_meta{$contig}{$name}{$type}{$nb}{$key};
							}
						}

						my $gene_id = 'gene_'.$name;
						my $mrna_id = 'mRNA_'.$name;
						my $cds_id = 'CDS_'.$name;
						my %gene_tags = (%common_tags, 'ID' => $gene_id);
						my %mrna_tags = (%common_tags, 'ID' => $mrna_id, 'Parent' => $gene_id);
						my %cds_tags = (%common_tags, 'ID' => $cds_id, 'Parent' => $mrna_id);

						my $gene_feature = AGAT::SeqFeatureLite->new(
							-seq_id => $contig, -source_tag => 'AGAT', -primary_tag => 'gene',
							-start => $start, -end => $end, -phase => '.', -strand => $featuredir,
							-tag => \%gene_tags
						);
						my $mrna_feature = AGAT::SeqFeatureLite->new(
							-seq_id => $contig, -source_tag => 'AGAT', -primary_tag => 'mRNA',
							-start => $start, -end => $end, -phase => '.', -strand => $featuredir,
							-tag => \%mrna_tags
						);
						my $cds_feature = AGAT::SeqFeatureLite->new(
							-seq_id => $contig, -source_tag => 'AGAT', -primary_tag => 'CDS',
							-start => $start, -end => $end, -phase => 0, -strand => $featuredir,
							-tag => \%cds_tags
						);

						$omniscient->{'level1'}{'gene'}{lc($gene_id)} = $gene_feature;
						push @{$omniscient->{'level2'}{'mRNA'}{lc($gene_id)}}, $mrna_feature;
						push @{$omniscient->{'level3'}{'CDS'}{lc($mrna_id)}}, $cds_feature;
						next;
					}
					
					# Shift to exon for allowing multiple exons genes
					my $realType = $type;											
					if ($type eq "rRNA"){
						$realType = "exon";
					}

					# Create unique ID
					my $id = $realType."_".$name;
					if(! exists_keys($hashID,($id)) ){
						$hashID->{$id}++;
					}
					else {
						$id = $id."_".$hashID->{$id};
						$hashID->{$id}++;
					}
					
					# create feature
					my %tags = ('ID' => $id, 'Name' => $gene_name, 'locus_tag' => $name);
					if (exists $feature_meta{$contig}{$name}{$type}{$nb}) {
						foreach my $key (keys %{$feature_meta{$contig}{$name}{$type}{$nb}}) {
							$tags{$key} = $feature_meta{$contig}{$name}{$type}{$nb}{$key};
						}
					}

					my $feature = AGAT::SeqFeatureLite->new(-seq_id => $contig,
																-source_tag => "AGAT",
																-primary_tag => $realType,
																-start => $start,
																-end => $end ,
																-phase => ".",
																-strand => $featuredir,
																-tag => \%tags
																) ;
					
					if ($type eq "rRNA"){
						create_or_replace_tag($feature , "agat_parent_type", $type)
					}

					if ($realType eq "mRNA" or $realType eq "tRNA"  or $realType eq "rRNA" or $realType eq "orf" ){
						push (@{$omniscient->{"level2"}{$realType}{lc($name)}}, $feature);
					} else {
						push (@{$omniscient->{"level3"}{$realType}{lc($name)}}, $feature);

					}	
				}
			}
		}
	}
}

__END__

=head1 NAME

agat_convert_mfannot2gff.pl

=head1 DESCRIPTION

Conversion utility for MFannot "masterfile" annotation produced by the MFannot
pipeline (http://megasun.bch.umontreal.ca/RNAweasel/). Reports GFF3 format.
Standalone and intron-encoded ORFs are represented as gene, mRNA and CDS
features; intron-encoded ORFs retain their host gene and intron annotations.

=head1 SYNOPSIS

    agat_convert_mfannot2gff.pl -m <mfannot> -o <gff>
    agat_convert_mfannot2gff.pl --help

=head1 COPYRIGHT AND LICENSE

Copyright (C) 2015, Brandon Seah (kbseah@mpi-bremen.de)
... GPL-3 ...
modified by jacques dainat 2017-11

=head1 OPTIONS

=over 8

=item B<-m> or B<-i> or B<--mfannot> <file>

The mfannot input file

=item B<-o>, B<--out> or B<--output> <file>

Output GFF file to create. If no output file is specified, the output will be
written to STDOUT.

=item B<-h> or B<--help>

Display this helpful text.

=item B<-v> or B<--verbose> <int>

Verbosity, choice are 0,1,2,3,4. 0 is quiet, 1 is normal, 2,3,4 is more verbose. Default 1.

=back

=head1 FEEDBACK

For questions, suggestions, or general discussions about AGAT, please use the AGAT community forum:
https://github.com/NBISweden/AGAT/discussions

=head1 BUG REPORTING

Bug reports should be submitted through the AGAT GitHub issue tracker:
https://github.com/NBISweden/AGAT/issues

=cut

AUTHOR - Jacques Dainat
