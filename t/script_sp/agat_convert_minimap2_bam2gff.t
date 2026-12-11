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

# -------------------------- check agat_convert_minimap2_bam2gff.pl --------------------------

my $script = $script_prefix . catfile($bin_dir, "agat_convert_minimap2_bam2gff.pl");

{ ok(system("$script -h 1>\/dev\/null") == 0, "help $script"); }

{
    my $dir = setup_tempdir();
    my $outtmp = catfile($dir,'tmp.gff');
    my $result = "$output_folder/agat_convert_minimap2_bam2gff_1.gff";
    check_quiet_run(
        "$script -i " . catfile($input_folder,'test_minimap2.sam') . " --sam -o $outtmp"
    );
    check_diff($outtmp, $result, 'output agat_convert_minimap2_bam2gff.pl');
}

{
    my $dir = setup_tempdir();
    my $extended_sam = catfile($dir, 'extended.sam');
    my $legacy_sam = catfile($dir, 'legacy.sam');
    my $extended_gff = catfile($dir, 'extended.gff');
    my $legacy_gff = catfile($dir, 'legacy.gff');

    for my $input (
        [$extended_sam, '2S10=1X9=20N5=1X4=1I9M1X'],
        [$legacy_sam,   '2S20M20N10M1I10M'],
    ) {
        open my $sam, '>', $input->[0] or die "Cannot write $input->[0]: $!";
        print {$sam} "\@SQ\tSN:chr1\tLN:1000\n";
        for my $read (['forward', 0], ['reverse', 16]) {
            print {$sam} join("\t", $read->[0], $read->[1], 'chr1', 100, 60,
                $input->[1], '*', 0, 0, 'A' x 43, '*', 'NM:i:3', 'AS:i:37'), "\n";
        }
        close $sam or die "Cannot close $input->[0]: $!";
    }

    is(check_quiet_run("$script -i $extended_sam -o $extended_gff"), 0,
        'extended CIGAR SAM conversion succeeds');
    is(check_quiet_run("$script -i $legacy_sam -o $legacy_gff"), 0,
        'equivalent M CIGAR SAM conversion succeeds');
    check_diff($extended_gff, $legacy_gff, 'extended and M CIGARs produce the same GFF');

    open my $gff, '<', $extended_gff or die "Cannot read $extended_gff: $!";
    my @features = grep { !/^#/ && /\S/ } <$gff>;
    close $gff;
    chomp @features;
    is_deeply(\@features, [
        "chr1\test2genome\tcDNA_match\t100\t159\t37\t+\t.\tID=match1;aligned_identity=92.5",
        "chr1\test2genome\tcDNA_match_part\t100\t119\t37\t+\t.\tID=match1.p1;Parent=match1;Target=forward 3 22",
        "chr1\test2genome\tcDNA_match_part\t140\t159\t37\t+\t.\tID=match1.p1;Parent=match1;Target=forward 23 43",
        "chr1\test2genome\tcDNA_match\t100\t159\t37\t-\t.\tID=match2;aligned_identity=92.5",
        "chr1\test2genome\tcDNA_match_part\t100\t119\t37\t-\t.\tID=match2.p1;Parent=match2;Target=reverse 22 41",
        "chr1\test2genome\tcDNA_match_part\t140\t159\t37\t-\t.\tID=match2.p1;Parent=match2;Target=reverse 1 21",
    ], 'extended CIGAR preserves genomic and query coordinates on both strands');

    SKIP: {
        skip 'samtools is not available', 5 unless system('command -v samtools >/dev/null 2>&1') == 0;
        my $bam = catfile($dir, 'extended.bam');
        my $bam_gff = catfile($dir, 'bam.gff');
        is(system('samtools', 'view', '-b', '-o', $bam, $extended_sam), 0,
            'create BAM with extended CIGAR');
        is(check_quiet_run("$script -i $bam -o $bam_gff"), 0,
            'extended CIGAR BAM conversion succeeds');
        check_diff($bam_gff, $extended_gff, 'SAM and BAM produce the same GFF');
    }
}



done_testing();
