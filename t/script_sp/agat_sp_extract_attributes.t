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

# --------check agat_sp_extract_attributes.pl-------------

my $script = $script_prefix . catfile($bin_dir, "agat_sp_extract_attributes.pl");

{ ok(system("$script -h 1>\/dev\/null") == 0, "help $script"); }

{
    my $dir = setup_tempdir();
    my $result = "$output_folder/agat_sp_extract_attributes_1.txt";
    my $outtmp = catfile($dir,'tmp.gff');
    my $outtmpres = catfile($dir,'tmp_protein_id.gff');
    check_quiet_run(
        "$script --gff " . catfile($input_folder,'1.gff') .
        " --att protein_id -o $outtmp"
    );
    check_diff($outtmpres, $result, 'output agat_sp_extract_attributes.pl');
}

# No attribute given: selected features are written as GFF with all attributes kept
{
    my $dir = setup_tempdir();
    my $outtmp = catfile($dir,'tmp_mrna.gff');
    check_quiet_run(
        "$script --gff " . catfile($input_folder,'1.gff') .
        " -p mrna -o $outtmp"
    );
    open(my $fh, '<', $outtmp) or die "Cannot open $outtmp: $!";
    my @lines = grep { !/^#/ } <$fh>;
    close $fh;
    ok(scalar(@lines) > 0, 'features written when no attribute given');
    is(scalar(grep { (split /\t/)[2] ne 'mRNA' } @lines), 0, 'only requested feature type written');
    is(scalar(grep { (split /\t/)[8] !~ /Parent=.*biotype=/ } @lines), 0, 'all attributes kept');
}

done_testing();
