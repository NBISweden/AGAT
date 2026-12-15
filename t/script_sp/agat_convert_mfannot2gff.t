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

# -------------------------- check agat_convert_mfannot2gff -------------------------

my $script = $script_prefix . catfile($bin_dir, "agat_convert_mfannot2gff.pl");

{  ok(system("$script -h 1>\/dev\/null") == 0, "help $script"); }

{
    my $dir = setup_tempdir();
    my $outtmp = catfile($dir, 'tmp1.gff');
    my $result = "$output_folder/agat_convert_mfannot2gff_1.gff";
    check_quiet_run("$script --mfannot " . catfile($input_folder, 'agat_convert_mfannot2gff_test.mfannot') . " -o $outtmp");
    check_diff($outtmp, $result, 'output agat_convert_mfannot2gff.pl case 1');
}

{
    my $dir = setup_tempdir();
    my $outtmp = catfile($dir, 'tmp2.gff');
    my $result = "$output_folder/agat_convert_mfannot2gff_2.gff";
    check_quiet_run("$script --mfannot " . catfile($input_folder, 'agat_convert_mfannot2gff_test2.mfannot') . " -o $outtmp");
    check_diff($outtmp, $result, 'output agat_convert_mfannot2gff.pl case 2');
    open my $gff, '<', $outtmp or die "Cannot open $outtmp: $!";
    my $output = do { local $/; <$gff> };
    close $gff;
    like($output, qr/\tCDS\t2151\t3236\t\.\t-\t0\t[^\n]*Name=orf361;Note=LAGLIDADG;[^\n]*host_gene=cox1;host_intron=I4/, 'reverse-strand intron ORF');
}

for my $issue (533, 582) {
    my $dir = setup_tempdir();
    my $outtmp = catfile($dir, "test_issue$issue.gff");
    my $input = catfile($input_folder, "agat_convert_mfannot2gff_issue$issue.mfannot");
    my $result = catfile($output_folder, "agat_convert_mfannot2gff_issue$issue.gff");
    is(check_quiet_run("$script --mfannot $input -o $outtmp"), 0, "issue $issue conversion succeeds");
    check_diff($outtmp, $result, "output agat_convert_mfannot2gff.pl issue $issue");

    open my $gff, '<', $outtmp or die "Cannot open $outtmp: $!";
    my @lines = <$gff>;
    close $gff;
    my @rns = grep { /\trRNA\t.*\bName=rns(?:;|$)/ } @lines;
    is(scalar @rns, 1, "issue $issue has one rns rRNA");
    unlike(join('', @lines), qr/\tmRNA\t[^\n]*\bName=rns(?:;|$)/, "issue $issue has no rns mRNA");
    if ($issue == 533) {
        like(join('', @lines), qr/\tCDS\t4495\t5355\t\.\t\+\t0\t[^\n]*Name=orf286;Note=GIY;[^\n]*host_gene=cox2;host_intron=I1/, 'GIY intron ORF');
        like(join('', @lines), qr/\tCDS\t10381\t11268\t\.\t\+\t0\t[^\n]*Name=orf295;Note=LAGLIDADG;[^\n]*host_gene=cob;host_intron=I2/, 'LAGLIDADG intron ORF');
        like(join('', @lines), qr/\tCDS\t3273\t3959\t\.\t\+\t0\t[^\n]*Name=orf228/, 'standalone ORF');
        unlike(join('', @lines), qr/\t(?:gene|mRNA)\t[^\n]*\bName=Sig-/i, 'signal markers are not genes');
        like(join('', @lines), qr/\tregion\t2\t7\t[^\n]*\bName=Sig-HindIII_1(?:;|$)/, 'restriction site coordinates are retained as a region');
    }
    else {
        like(join('', @lines), qr/\texon\t1\t2696\t\.\t\+\t\.\t[^\n]*Name=rnl/, 'legacy rnl starts at the first base');
    }
}

{
    my $dir = setup_tempdir();
    my $outtmp = catfile($dir, 'test_issue599.gff');
    my $result = catfile($output_folder, 'agat_convert_mfannot2gff_issue599.gff');
    my $input = catfile($input_folder, 'agat_convert_mfannot2gff_issue599.mfannot');
    check_quiet_run("$script --mfannot $input -o $outtmp");
    check_diff($outtmp, $result, 'output agat_convert_mfannot2gff.pl issue 599');

    my $input_without_version = catfile($dir, 'test_issue599_no_version.mfannot');
    open my $source, '<', $input or die "Cannot open $input: $!";
    open my $target, '>', $input_without_version or die "Cannot write $input_without_version: $!";
    my $removed_version = 0;
    while (my $line = <$source>) {
        if ($line =~ /^;;\s+version\s+v?\d+\.\d+/i) {
            $removed_version++;
            next;
        }
        print {$target} $line;
    }
    close $source;
    close $target;
    is($removed_version, 1, 'modern fixture version header removed');

    my $outtmp_no_version = catfile($dir, 'test_issue599_no_version.gff');
    check_quiet_run("$script --mfannot $input_without_version -o $outtmp_no_version");
    check_diff($outtmp_no_version, $result, 'modern MFannot detected without version header');
}




{
    my $dir = setup_tempdir();
    my $input = catfile($dir, 'marker_semantics.mfannot');
    my $outtmp = catfile($dir, 'marker_semantics.gff');
    open my $mfannot, '>', $input or die "Cannot write $input: $!";
    print {$mfannot} ">marker_test gc=4\n";
    print {$mfannot} "; G-Sig-HindIII_1 ==> point\n";
    print {$mfannot} "; G-trnA(aaa) ==> start;; mfannot: /note=test\n";
    print {$mfannot} "     1  A\n";
    print {$mfannot} "; G-Sig-BamHI ==> point\n";
    print {$mfannot} "     2  CGT!TGC\n";
    print {$mfannot} "; G-trnA(aaa) ==> end\n";
    print {$mfannot} ">group_test gc=4\n";
    print {$mfannot} "; G-atp6 ==> start;; mfannot: /note=test\n";
    print {$mfannot} "     1  ACGT!TGC\n";
    print {$mfannot} "; G-atp6-I1 ==> start;; mfannot: /group=IB\n";
    print {$mfannot} "     8  A\n";
    print {$mfannot} "; G-atp6-I1 ==> end\n";
    print {$mfannot} "; G-atp6 ==> end\n";
    print {$mfannot} ">rna_test gc=4\n";
    print {$mfannot} "; G-RNA ==> start\n";
    print {$mfannot} "     1  ACGT\n";
    print {$mfannot} "; G-RNA ==> end\n";
    close $mfannot;

    is(check_quiet_run("$script --mfannot $input -o $outtmp"), 0, 'marker semantics conversion succeeds');
    open my $gff, '<', $outtmp or die "Cannot open $outtmp: $!";
    my $output = do { local $/; <$gff> };
    close $gff;
    like($output, qr/\tregion\t1\t1\t[^\n]*Name=Sig-HindIII_1/, 'point marker at first base');
    like($output, qr/\tregion\t2\t2\t[^\n]*Name=Sig-BamHI/, 'point marker after first base');
    like($output, qr/\ttRNA\t1\t7\t[^\n]*Name=trnA\(aaa\)/, 'start coordinate and exclamation-mark sequence length');
    like($output, qr/\tintron\t[^\n]*Name=atp6;group=IB/, 'modern intron group qualifier retained');
    like($output, qr/\tRNA\t1\t4\t[^\n]*Name=RNA/, 'generic RNA feature remains RNA');
}

done_testing();
