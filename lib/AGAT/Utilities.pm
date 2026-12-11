#!/usr/bin/perl -w

package AGAT::Utilities;

use strict;
use warnings;
use Time::Piece;
use Time::Seconds;
use POSIX qw(strftime);
use Scalar::Util qw(reftype);
use IO::Uncompress::Gunzip qw($GunzipError);
use Bio::DB::Fasta;
use File::Spec;
use File::Temp;
use Exporter;

our @ISA = qw(Exporter);
our @EXPORT = qw(exists_keys exists_undef_value get_proper_codon_table surround_text open_maybe_gz open_indexed_fasta
sizedPrint activate_warning_limit print_time dual_print dual_print1 dual_print2 file_text_line print_wrap_text
string_sep_to_hash get_memory_usage print_omniscient_keys get_nbline start_script end_script 
set_progression_counter update_progression_counter
$LOGGING $AGAT_TMP $AGAT_LOG $CONFIG $LEVELS $COMON_TAG $AGAT_GFF_INPUT_FILE);

#	-----------------------------------CONSTANT-----------------------------------
our $LOGGING  = {};  # global hash
our $SCRIPT   = {};  # global hash to store script information e.g. ARGV, start_time
our $CONFIG   = {};  # global hash
our $LEVELS   = {};  # global hash
our $AGAT_GFF_INPUT_FILE = {}; # To store information about GFF input file. Filled in select_gff_format subroutine to be sure the input is a GFF.
our $AGAT_TMP ="agat_tmp"; # temporary directory
our $AGAT_LOG = "agat_log"; # log directory
# Comon_tag is used in old gff format and in gtf (with gene_id) to group features together.
# Priority to comonTag compare to sequential read. The tag can be specified by the user via the agat yaml config file
our $COMON_TAG = {}; # global hash

=head1 SYNOPSIS

 package containing utility tools

=head1 DESCRIPTION



=head1 AUTHOR

    Jacques Dainat - jacques.dainat@nbis.se

=cut

#check if reference exists in hash. Deep infinite : hash{a} or hash{a}{b} or hash{a}{b}{c}, etc.
# usage example: exists_keys($hash_omniscient,('level3','cds',$level2_ID)
sub exists_keys {
    my ($hash, @keys) = @_;

    for my $key (@keys) {
    	if (ref $hash ne 'HASH' or ! exists $hash->{$key}) {
    		return '';
    	}
		  $hash = $hash->{$key};
    }
    return 1;
}


# @Purpose: check if a value is undef in hash recursively (potentialy due to autovivification)
# @input: 1 =>  hash reference
# @output 1 => bolean
sub exists_undef_value {
    my ($hash) = @_;

    if (ref $hash ne 'HASH'){ print "It is not a hash you provided\n";return ''; }
    my $result = undef;

    foreach my $key (keys %{$hash}) {
      if (ref $hash->{$key} eq 'HASH'){
        if ( exists_undef_value($hash->{$key})){return 1;};
      }
      else{
		    if(! defined $hash->{$key}){
          return 1;
        }
      }
    }
    return '';
}

# @Purpose: open a file, if gzipped it will open it with IO::Uncompress::Gunzip
# @input: 1 =>  string (file name)
# @output 1 => filehandle
sub open_maybe_gz {
    my ($file) = @_;

    if ($file =~ /\.gz$/i) {
        my $fh = IO::Uncompress::Gunzip->new($file)
            or die "Cannot gunzip $file: $GunzipError\n";
        return $fh;
    }
    else {
        open my $fh, '<', $file
            or die "Cannot open $file: $!\n";
        return $fh;
    }
}

# The second return value keeps the temporary FASTA and its index alive.
sub open_indexed_fasta {
    my ($file) = @_;
    die "open_indexed_fasta requires two return values to retain temporary files\n"
        unless wantarray;

    if (-d $file) {
        warn "FASTA directory '$file' is passed to BioPerl without checking its wrapping\n";
        return (Bio::DB::Fasta->new($file), undef);
    }

    my ($needs_wrap, $width, $previous, $line_length, $header, $nonspace,
        $newline, $line_number) = (0, undef, undef, 0, 0, 0, undef, 0);

    _visit_fasta_fragments($file, sub {
        my ($part, $start, $end) = @_;
        if ($start) {
            $line_number++;
            $line_length = 0;
            $header = substr($part, 0, 1) eq '>';
            $nonspace = 0;
        }
        $line_length += length $part;
        $nonspace ||= $part =~ /\S/;
        return unless $end;

        my $ending = $part =~ /\r\n\z/ ? 2 : $part =~ /\n\z/ ? 1 : 0;
        if ($ending) {
            $needs_wrap = 1 if defined($newline) && $ending != $newline;
            $newline = $ending unless defined $newline;
        } else {
            $needs_wrap = 1;
        }
        if ($header) {
            die "FASTA header on line $line_number of '$file' exceeds BioPerl's 65535-byte limit\n"
                if $line_length > 65535;
            $needs_wrap = 1 if defined($previous) && $previous > $width;
            ($width, $previous) = (undef, undef);
        } elsif (!$nonspace) {
            $needs_wrap = 1;
        } else {
            my $bases = $line_length - $ending;
            $needs_wrap = 1 if $line_length > 65535;
            $needs_wrap = 1 if defined($previous) && $previous != $width;
            $width = $bases unless defined $width;
            $previous = $bases;
        }
    });
    $needs_wrap = 1 if defined($previous) && $previous > $width;

    return (Bio::DB::Fasta->new($file), undef) unless $needs_wrap;

    my $tempdir = File::Temp->newdir('agat-fasta-XXXXXXXX', TMPDIR => 1, CLEANUP => 1);
    my $wrapped = File::Spec->catfile("$tempdir", 'sequences.fa');
    open my $out, '>:raw', $wrapped or die "Cannot write temporary FASTA '$wrapped': $!\n";
    my ($is_header, $column, $possibly_blank, $has_nonspace, $line_pos, $line_column) = (0, 0);
    _visit_fasta_fragments($file, sub {
        my ($part, $start, $end) = @_;
        if ($start) {
            $is_header = substr($part, 0, 1) eq '>';
            if ($is_header && $column) {
                print {$out} "\n" or die "Cannot write temporary FASTA '$wrapped': $!\n";
                $column = 0;
            }
            $possibly_blank = !$is_header && $part =~ /\A\s/;
            $has_nonspace = 0;
            if ($possibly_blank) {
                $line_pos = tell($out);
                die "Cannot determine position in temporary FASTA '$wrapped': $!\n" if $line_pos < 0;
                $line_column = $column;
            }
        }
        $has_nonspace ||= $part =~ /\S/ if $possibly_blank;
        $part =~ s/\r?\n\z// if $end;
        if ($is_header) {
            print {$out} $part or die "Cannot write temporary FASTA '$wrapped': $!\n";
            print {$out} "\n" or die "Cannot write temporary FASTA '$wrapped': $!\n" if $end;
        } else {
            if ($column && length $part) {
                my $take = 80 - $column;
                my $piece = substr($part, 0, $take, '');
                print {$out} $piece or die "Cannot write temporary FASTA '$wrapped': $!\n";
                $column += length $piece;
                if ($column == 80) {
                    print {$out} "\n" or die "Cannot write temporary FASTA '$wrapped': $!\n";
                    $column = 0;
                }
            }
            if (length $part) {
                $column = length($part) % 80;
                $part =~ s/(.{80})/$1\n/gs;
                print {$out} $part or die "Cannot write temporary FASTA '$wrapped': $!\n";
            }
            if ($end && $possibly_blank && !$has_nonspace) {
                seek($out, $line_pos, 0) or die "Cannot seek in temporary FASTA '$wrapped': $!\n";
                truncate($out, $line_pos) or die "Cannot truncate temporary FASTA '$wrapped': $!\n";
                $column = $line_column;
            }
        }
    });
    print {$out} "\n" or die "Cannot write temporary FASTA '$wrapped': $!\n" if $column;
    close $out or die "Cannot close temporary FASTA '$wrapped': $!\n";

    return (Bio::DB::Fasta->new($wrapped), $tempdir);
}

# Deliver bounded fragments, retaining the final byte until the line ending is known.
sub _visit_fasta_fragments {
    my ($file, $visit) = @_;
    open my $fh, '<:raw', $file or die "Cannot open FASTA '$file': $!\n";
    my ($buffer, $start) = ('', 1);
    while (1) {
        my $read = read($fh, my $chunk, 65536);
        die "Cannot read FASTA '$file': $!\n" unless defined $read;
        last unless $read;
        $buffer .= $chunk;
        my $offset = 0;
        while ((my $end = index($buffer, "\n", $offset)) >= 0) {
            my $part = substr($buffer, $offset, $end - $offset + 1);
            $visit->($part, $start, 1);
            $start = 1;
            $offset = $end + 1;
        }
        substr($buffer, 0, $offset, '') if $offset;
        if (length($buffer) > 65536) {
            my $part = substr($buffer, 0, length($buffer) - 1, '');
            $visit->($part, $start, 0);
            $start = 0;
        }
    }
    $visit->($buffer, $start, 1) if length $buffer;
    close $fh or die "Cannot close FASTA '$file': $!\n";
}

# save @ARGV and starting time
sub start_script{
	$SCRIPT->{start_time} = time();
	$SCRIPT->{ARGV} = \@ARGV;
}

sub end_script{
	my ($fh) = @_;

	my $nice_time = strftime "%m/%d/%Y at %Hh%Mm%Ss", localtime;
	my $start_run = $SCRIPT->{start_time};
	my $end_run   = time();
	my $run_time  = $end_run - $start_run;
	my $command_line = join(" ", @{$SCRIPT->{ARGV}});

	my $message1 = file_text_line({ string => "Job done in $run_time seconds\n", char => "-", prefix => "\n" });
	dual_print1 ($message1);
	print $fh $message1 if (defined $fh && defined fileno($fh) && fileno($fh) != 1);
	
	#dual_print({ string => "\n", local_verbose => 1});
	#dual_print ({ 'string' => sizedPrint("------ Job done in $run_time seconds ------",80, "\n"), local_verbose => 1});
	
	my $message2 = "command : $0 $command_line\n";
	dual_print1 ($message2);
	print $fh $message2 if (defined $fh && defined fileno($fh) && fileno($fh) != 1);
	
	my $message3 = "date : ".strftime("%m/%d/%Y at %Hh%Mm%Ss", localtime($start_run))."\n";
	dual_print1 ($message3);
	print $fh $message3 if (defined $fh && defined fileno($fh) && fileno($fh) != 1);

	dual_print1 ("Job done! Bye Bye!\n\n");
}

# @Purpose: check if the table codon is available in bioperl
# @input: 1 =>  integer
# @output 1 => integer
sub get_proper_codon_table {
  my ($codon_table_id_original) = @_;
  my $codonTable = Bio::Tools::CodonTable->new( -id => $codon_table_id_original);
  my $codon_table_id_bioperl = $codonTable->id;
  
  # To deal with empty result in version of bioperl < april 2024 when asking with table 0 (it was returning an empty string)
  if (! defined($codon_table_id_bioperl)){
	$codon_table_id_bioperl = 1 ; # default codon table
  }

  if ($codon_table_id_original == 0 and  $codon_table_id_original != $codon_table_id_bioperl){
    $codonTable->warn("Your version of bioperl do not handle codon table 0\n".
    "see https://github.com/bioperl/bioperl-live/pull/315\n".
    "It uses codon table $codon_table_id_bioperl instead.");
  }
  
  dual_print1 ("Codon table ".$codon_table_id_bioperl." in use. You can change it using the appropriate parameter.\n");
  return $codon_table_id_bioperl;
}

# the warning message will be filtered to be printed only $nb_warnings times
# To use it in a script do: my %warnings; activate_warning_limit(\%warnings, $nb_warnings);
# @input: 2 => empty hash, Int
# @output 0 => None
sub activate_warning_limit{
	my ($warnings_hash,$nb_warnings) = @_;

	if (! $nb_warnings){ $nb_warnings = 10;} # Handle to not print to much warning

		$SIG{__WARN__} = sub {
		my $message = shift;

		$warnings_hash->{$message}++;

		if ($warnings_hash->{$message} <= $nb_warnings){
			print "WARNING: ".$message;
		}
		if($warnings_hash->{$message} == $nb_warnings){
			print "************** Too much WARNING of this type we skip the next **************\n";
		}
	};
}

# --------------------------------\\ PRINT //-----------------------------------

# @Purpose: allows to add a frame to a string to print
# @input: 4 =>  String (What has to be printed), int (size of the canevas),
#               Char (character to use to make the frame),
#								String (extra to print at the end after the frame)
# @output 1 => String
#e.g. surround_text("- Start parsing -",80,"*")
#  ********************************************************************************
#  *                              - Start parsing -                               *
#  ********************************************************************************
#
sub surround_text{
  my ($term, $size, $char, $extra) = @_;

   my $frame= $char x $size;
  $frame.="\n";

  my $result = $frame;

  my @lines = split(/\n/,$term);

  	foreach my $line (@lines){

			while ( defined($line) ){
				$line=~ s/^\s+//; #removing leading white spaces
				$line=~ s/\s+$//; #removing trailing white spaces
				$result .= "$char";

	  		my $sizeTerm=length($line)+2; # add 2 extra characters beginning and end of line
		  	if ($sizeTerm > $size ){
			    my $lineout = substr($line, 0,($size - 2),"");
					$lineout .= "$char\n";
					$result .= $lineout;
		 	 	}
		 		else{
			    my $nbBlancBefore=int(($size-$sizeTerm) / 2);
			    my $nbBlancAfter = ($size-$sizeTerm) - $nbBlancBefore;
			    my $lineout =  " " x $nbBlancBefore;
			    $lineout .= $line;
			    $lineout .= " " x $nbBlancAfter;
					$lineout .= "$char\n";
					$result .= $lineout;
					$line  = undef;
		  	}
			}
	}
	$result .= "$frame";
	if($extra){$result .= "$extra";}
	return $result;
}

# e.g.  file_text_line({ string => "parse options and metadata", char => "-" })
# -------------------------- parse options and metadata --------------------------
#
sub file_text_line{
  my ($args) = @_;

  # -------------- OUTPUT --------------
	my $result = "";

	# -------------- INPUT --------------
	# Check we receive a hash as ref
	if(ref($args) ne 'HASH'){ warn "Hash Arguments expected for file_text_line. Please check the call.\n";exit;	}
	# -- Declare all variables and fill them --
	my ($term, $size, $char, $extra);
	# string to print
	if( defined($args->{string})) {$term = $args->{string};} else{ $term=" ";}
	#size line
	if( ! defined($args->{size}) ) { $size = 80;} else{ $size = $args->{size}; }
	# character to fill the line with
	if( ! defined($args->{char}) ) { $char = "-";} else{ $char = $args->{char}; }
	# to add at the end
	if( ! defined($args->{extra}) ) { $extra = undef;} else{ $extra = $args->{extra}; }
	# to add at the beginning
	if( defined($args->{prefix}) ) { $result = $args->{prefix};}

 # -------------- MAIN --------------
  my @lines = split(/\n/,$term);

  	foreach my $line (@lines){
			$line=~ s/^\s+//; #removing leading white spaces
			$line=~ s/\s+$//; #removing trailing white spaces
			$line =" $line ";

			while ( defined($line) ){

	  		my $sizeTerm=length($line);
		  	if ($sizeTerm > $size ){
			    my $lineout = substr($line, 0,($size),"");
					$lineout .= "\n";
					$result .= $lineout;
		 	 	}
		 		else{
			    my $nbCharBefore=int(($size-$sizeTerm) / 2);
			    my $nbCharAfter = ($size-$sizeTerm) - $nbCharBefore;
			    my $lineout =  $char x $nbCharBefore;
			    $lineout .= $line;
			    $lineout .= $char x $nbCharAfter;
					$lineout .= "\n";
					$result .= $lineout;
					$line  = undef;
		  	}
			}
	}
	# add extra
	if($extra){$result .= "$extra";}

	return $result;
}

sub print_wrap_text{
  my ($term, $size, $extra) = @_;

  # -------------- OUTPUT --------------
	my $result = "";
 # -------------- MAIN --------------
  my @lines = split(/\n/,$term);

  	foreach my $line (@lines){
			while ( defined($line) ){

	  		my $sizeTerm=length($line);
		  	if ($sizeTerm > $size ){
			    $result .= substr($line, 0,($size),"");
					$result .= "\n";
		 	 	}
		 		else{
					$result .= "$line\n";
					$line  = undef;
				}
			}
	}
	# add extra
	if($extra){$result .= "$extra";}

	return $result;
}

# @Purpose: Print a String in a specified String size. Add space before and after String to
# center it in a decided String Size. If String is longer that Int, we shrink it.
# @input: 2 => String (to be print), Int (size to print the string)
# @output 1 => String
sub sizedPrint{
  my ($term,$size,$extra) = @_;
  my $result;
  my $sizeTerm = (defined($term)) ? length($term) : 0; #defined to deal with string/int 0
  if ($sizeTerm > $size ){
    $result=substr($term, 0,$size);
    return $result;
  }
  else{
    my $nbBlanc=$size-$sizeTerm;

    my $float = $nbBlanc/2;
    my $nbBlanc_before = sprintf "%.0f", $float;
    my $nbBlanc_after = $nbBlanc - $nbBlanc_before;

    $result="";
    for (my $i = 0; $i < $nbBlanc_before; $i++){
      $result.=" ";
    }
    $result.=$term;
    for (my $i = 0; $i < $nbBlanc_after; $i++){
      $result.=" ";
    }
		# add extra
		if($extra){$result .= "$extra";}

    return $result;
  }
}

# add stamotime as suffux before printing
# print like [10:31:23] string
sub print_time{
  my $t = localtime;
  my $line = "[".$t->hms."] @_\n";
  print $line;
}

# @purpose: call dual print directly (this use verbose 1 by default) - equivalent to debug. verbose 0 is quiet, verbose 1 is normal, verbose 2 is equivalent to debug
# convenient to to dual_print1 "blabla" instead of dual_print({ string => "blabla" });
sub dual_print1{
	my ($message) = @_;
	dual_print({ string => $message });
}

# @purpose: call dual print directly with local_verbose 2 - equivalent to debug. verbose 0 is quiet, verbose 1 is normal, verbose 2 is equivalent to debug
sub dual_print2{
	my ($message) = @_;
	dual_print({ string => $message, local_verbose => 2 });
}

# @purpose: Save to a hash and print once parallel excecution merge
# @input: 3 => hash, fh, string, integer
# @output 0 => None
sub dual_print{
	
	# -------------- INPUT --------------
	my ($args) = @_;
	# Check we receive a hash as ref
	if(ref($args) ne 'HASH'){ warn "Hash Arguments expected for dual_print. Please check the call.\n";
							my ($package, $filename, $line, $subroutine) = caller(0);
							print "Called from subroutine: $subroutine at $filename line $line\n";
							exit;
	}
	# Fill the parameters
	my ($string);
	if( defined($args->{string})) {$string = $args->{string};} else {
		my ($package, $filename, $line, $subroutine) = caller(0);
		print "No string provided to dual_print! Called from subroutine: $subroutine at $filename line $line\n";
	} ;
	
	my ($local_verbose, $debug_only, $log_only, $perl_warning);
	if( defined($args->{local_verbose})) { $local_verbose = $args->{local_verbose}; } # /!\ autdeactivate 
	if( defined($args->{debug_only})) {$debug_only = $args->{debug_only};} ; # Print if it is for debug and debug_mode activated /!\ autdeactivate 
	if( defined($args->{log_only})) {$log_only = $args->{log_only};} ; # Print if ii is for debug and debug_mode activated /!\ autdeactivate 
	if( defined($args->{perl_warning})) { $perl_warning = $args->{perl_warning}; } # In case of hash (parallel processing) need to print to screen if warning from perl!


	# contained in the CONSTANT GLOBAL LOGGNING hash
	my ($hash, $log, $verbose, $debug_mode);

	if ( !$LOGGING ) {warn "Global LOGGING variable need to be defined!\n"; exit 1;}
	if( defined($LOGGING->{log})) {$log = $LOGGING->{log};} ; #log_file handler
	if( defined($LOGGING->{verbose})) {$verbose = $LOGGING->{verbose};} else { $verbose = 1; }; #if verbose no set (undef) we activate it with level1
	if( defined($LOGGING->{debug_mode})) {$debug_mode = $LOGGING->{debug_mode};} ; # If we are in debbug mode or not
	if( defined($LOGGING->{hash})) {$hash = $LOGGING->{hash};} ; # hash to store the message to print in case of parallel execution

	# If debug_mode on we always print
	# If debug_mode off we print only if it is not debug_only (specific a debug)
	if (!$debug_only or ($debug_mode)){

		if( $verbose ) {  # only 0 is quite mode
			if ( !$local_verbose or ($verbose >= $local_verbose) ){ # filter by verbosity level if set for the message
			 	# ----- Case Screen -----
				# skip if it is only for log
				if ( !$log_only ){ 
					# ---- parallel execution ----
					if ($hash){ 
						my $local_log = $LOGGING->{'hash'}{'local_log'};
						# perl warning case
						if ($perl_warning){
							print $string;
						}
						# split $string by space 
						my @checks=split / /,$string ;;
						$hash->{"message"}{$checks[0]}=$string;
					} else {
						print $string;
					}
				}
				# ----- Case log -----
				if($log){
					# ---- parallel execution ----
					if ($hash){
						my $local_log = $LOGGING->{'hash'}{'local_log'};
						# perl warning case 
						if ($perl_warning){
							print $string;
						}

						print $local_log $string;
	
					} else {
						print $log $string;
					}
				}
			}
		}
	}
	# auto deactivate 
	$args->{debug_only} = undef if (defined($args->{debug_only}));
	$args->{log_only} = undef if (defined($args->{log_only}));
	$args->{local_verbose} = undef if (defined($args->{local_verbose}));
}

# @Purpose: transform a String with separator into hash
# @input: 2 =>  string, char (the char is the separator)
# @output 1 => hash
sub string_sep_to_hash {
	my $sub_name = (caller(0))[3];
	# -------------- INPUT --------------
	my ($args) = @_;
	# Check we receive a hash as ref
	if(ref($args) ne 'HASH'){ warn "Hash Arguments expected for $sub_name. Please check the call.\n";exit;	}
	# Fill the parameters
	my ($string, $separator);
	if( defined($args->{string})) {$string = $args->{string};} else{ print "String parameter mandatory to use $sub_name!"; exit; }
	if( defined($args->{separator})) {$separator = $args->{separator};} else{ $separator = " ";}

	my %hash_result;
	my @values = split(/$separator/, $string);
   	foreach my $value (@values){
		$hash_result{$value}++;
	}
	return \%hash_result;
}

# ------------------------------------ DEBUG -----------------------------------

# print the omniscient hash structure
sub print_omniscient_keys {
    my ($ref, $prefix) = @_;
    $prefix //= '';

    if (ref $ref eq 'HASH') {
        my @keys = keys %$ref;
        my $key_path = $prefix eq '' ? '(root)' : $prefix;
        print "[$key_path] has ", scalar(@keys), " key(s)\n";

        foreach my $key (@keys) {
            my $val = $ref->{$key};
            my $type = reftype($val) || '';

            if ($type eq 'HASH') {
                my $new_prefix = $prefix eq '' ? $key : "$prefix.$key";
                print_omniscient_keys($val, $new_prefix);
            }
        }
    }
}

# @Purpose: Print the memory usage of the current process
sub get_memory_usage {
	my $pid = $$;
	my $mem_kb = 0;
	open my $fh, "<", "/proc/$pid/status" or die "Cannot open /proc/$pid/status: $!";
	while (<$fh>) {
		if (/^VmRSS:\s+(\d+)\s+kB/) {
			$mem_kb = $1;
			last;
		}
	}
	close $fh;
	my $mem_mb = sprintf("%.2f", $mem_kb / 1024);  # conversion KB -> MB avec 2 décimales
	return "${mem_mb} Mo";
}

# @Purpose: Count the number of line in a file
sub get_nbline {
	my ($local_file) = @_;
	my $nb_line_feature = 0;

	open(my $fh, '<', $local_file) or die "Cannot open file '$local_file': $!";
	while (my $line = <$fh>) {
		chomp $line;
		my @cols = split /\t/, $line;
		$nb_line_feature++ if @cols == 9;
	}
	close $fh;
	return $nb_line_feature;
}

# set a progression counter
sub set_progression_counter{
	my ($file) = @_;

	# progression bar deactivated
	return if (! $CONFIG->{progress_bar});

	open my $fh, '<', $file or die $!;
	my $count = 0;
	$count++ while <$fh>;
	close $fh;

	dual_print1 "$count lines to process...\n";
	$SCRIPT->{nb_line} = $count;

	return $count;
}

# update progression counter
sub update_progression_counter{
	my ($current_line) = @_;

	# progression bar deactivated
	return if (! $CONFIG->{progress_bar});
	
	# current_time is start_time if not set
	$SCRIPT->{current_time}  //= $SCRIPT->{start_time};

	# if more than X seconds since last update
	if ((2 - (time - $SCRIPT->{current_time})) < 0) {
      my $done = ($current_line*100)/$SCRIPT->{nb_line};
      $done = sprintf ('%.0f', $done);
	  local $| = 1; # Or use IO::Handle; STDOUT->autoflush; Use to print progression bar
      dual_print1 "\rProgress : $done %";
	  # update current time
      $SCRIPT->{current_time} = time;
    }
}

1;
