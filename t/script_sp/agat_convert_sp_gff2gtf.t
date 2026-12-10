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

# -------------------------- check agat_convert_sp_gff2gtf -------------------------

my $convert_sp_gff2gtf_out_folder = "$output_folder/agat_convert_sp_gff2gtf";
my $convert_sp_gff2gtf_in_folder = "$input_folder/agat_convert_sp_gff2gtf";
my $script = $script_prefix . catfile($bin_dir, "agat_convert_sp_gff2gtf.pl");

{ ok(system("$script -h 1>\/dev\/null") == 0, "help $script"); }

{
    my $dir = setup_tempdir();
    my $outtmp = catfile($dir,'tmp1.gtf');
    my $result = "$convert_sp_gff2gtf_out_folder/agat_convert_sp_gff2gtf_1.gtf";
    check_quiet_run(
        "$script --gff " . catfile($input_folder,'1.gff') . " --gtf_version 3 -o $outtmp"
    );
    check_diff($outtmp, $result, 'gff2gtf case1');
}

{
    my $dir = setup_tempdir();
    my $outtmp = catfile($dir,'tmp2.gtf');
    my $result = "$convert_sp_gff2gtf_out_folder/agat_convert_sp_gff2gtf_2.gtf";
    check_quiet_run(
        "$script --gff " . catfile($convert_sp_gff2gtf_in_folder,'stop_start_an_exon.gff') . " --gtf_version 3 -o $outtmp"
    );
    check_diff($outtmp, $result, 'gff2gtf case2');
}

{
    my $dir = setup_tempdir();
    my $outtmp = catfile($dir,'tmp3.gtf');
    my $result = "$convert_sp_gff2gtf_out_folder/agat_convert_sp_gff2gtf_3.gtf";
    check_quiet_run(
        "$script --gff " . catfile($convert_sp_gff2gtf_in_folder,'stop_split_over_two_exons.gff') . " --gtf_version 3 -o $outtmp"
    );
    check_diff($outtmp, $result, 'gff2gtf case3');
}

{
    my $dir = setup_tempdir();
    my $outtmp = catfile($dir,'tmp4.gtf');
    my $result = "$convert_sp_gff2gtf_out_folder/result_issue_245.gtf";
    check_quiet_run(
        "$script --gff " . catfile($convert_sp_gff2gtf_in_folder,'issue_245.gff') . " --gtf_version 3 -o $outtmp"
    );
    check_diff($outtmp, $result, 'gff2gtf issue245');
}

{
    my $dir = setup_tempdir();
    my $output = catfile($dir, 'topfeatures.gtf');
    my $input = catfile($input_folder, 'topfeatures_only_seq.gff');
    my $exit = check_quiet_run("$script --gff $input --gtf_version relax -o $output");
    is($exit, 0, 'relaxed GTF conversion succeeds with top-feature-only sequences');
    open my $fh, '<', $output or die "Cannot open $output: $!";
    my @features = grep { !/^#/ && /\S/ } <$fh>;
    close $fh;
    my @seq_types = map { my @fields = split /\t/; "$fields[0]:$fields[2]" } @features;
    is_deeply(\@seq_types, [
        'chr1:region', 'chr1:biological_region', 'chr1:gene', 'chr1:mRNA', 'chr1:exon',
        'chr2:biological_region', 'chr2:biological_region', 'chr3:region',
    ], 'relaxed GTF retains top features on all sequences');
}

{
    my $dir = setup_tempdir();
    my $output = catfile($dir, 'topfeatures-strict.gtf');
    my $input = catfile($input_folder, 'topfeatures_only_seq.gff');
    my $exit = check_quiet_run("$script --gff $input --gtf_version 3 -o $output");
    is($exit, 0, 'strict GTF conversion succeeds with top-feature-only sequences');
    open my $fh, '<', $output or die "Cannot open $output: $!";
    my @features = grep { !/^#/ && /\S/ } <$fh>;
    close $fh;
    my @seq_types = map { my @fields = split /\t/; "$fields[0]:$fields[2]" } @features;
    is_deeply(\@seq_types, [qw(chr1:gene chr1:transcript chr1:exon)],
        'strict GTF continues to filter unsupported top features');
}

done_testing();
