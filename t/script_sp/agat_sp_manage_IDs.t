#!/usr/bin/env perl
use strict;
use warnings;
use File::Path;
use FindBin qw($Bin);
use lib "$Bin/../lib";
use File::Spec::Functions qw(catfile catdir);
use Cwd qw(abs_path);
use AGAT::TestUtilities; 
use Test::More;

my $script_prefix = script_prefix();
my $root = abs_path(catdir($Bin, '..', '..'));
my $bin_dir = catdir($root, 'bin');
my $input_folder = catdir($Bin, 'in');
my $output_folder = catdir($Bin, 'out');
my $config = 'agat_config.yaml';

# --------check agat_sp_manage_IDs.pl-------------

my $script = $script_prefix . catfile($bin_dir, "agat_sp_manage_IDs.pl");

{ ok(system("$script -h 1>\/dev\/null") == 0, "help $script"); }

{
    my $dir = setup_tempdir();
    my $outtmp = catfile($dir,'tmp.gff');
    my $result = "$output_folder/agat_sp_manage_IDs_1.gff";
    check_quiet_run(
        "$script --gff " . catfile($input_folder,'1.gff') .
        " --prefix NBIS --ensembl --tair --type_dependent -o $outtmp"
    );
    check_diff($outtmp, $result, 'output agat_sp_manage_IDs.pl');
}

{
    my $dir = setup_tempdir();
    my $outtmp = catfile($dir,'issue597.gff');
    check_quiet_run(
        "$script --gff " . catfile($input_folder,'issue597.gff') .
        " -p level2 -p level3 -o $outtmp"
    );

    open my $fh, '<', $outtmp or die "Cannot read $outtmp: $!";
    my $output = do { local $/; <$fh> };
    close $fh;

    my @cds = grep { /\tCDS\t/ } split /\n/, $output;
    is(scalar @cds, 4, 'issue 597: all CDS records are preserved');
    like($output, qr/ID=cds-\d+;Parent=mrna-1/, 'issue 597: first CDS stays under mrna-1');
    like($output, qr/ID=cds-\d+;Parent=mrna-4/, 'issue 597: colliding original mRNA gets mrna-4');
}

done_testing();