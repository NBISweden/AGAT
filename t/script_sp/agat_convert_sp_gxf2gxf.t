#!/usr/bin/env perl
use strict;
use warnings;
use FindBin qw($Bin);
use File::Spec::Functions qw(catdir catfile);
use lib catdir($Bin, '..', 'lib');
use Cwd qw(abs_path);
use AGAT::TestUtilities; 
use Test::More;

my $script_prefix = script_prefix();
my $root = abs_path(catdir($Bin, '..', '..'));
my $bin_dir = catdir($root, 'bin');

# -------------------------- check agat_convert_sp_gxf2gxf -------------------------

my $script = $script_prefix . catfile($bin_dir, 'agat_convert_sp_gxf2gxf.pl');

{ ok(system("$script -h 1>/dev/null") == 0, "help $script"); }

{
    my $dir = setup_tempdir();
    my $input = catfile($Bin, 'in', 'topfeatures_only_seq.gff');
    my $output = catfile($dir, 'topfeatures.gff');
    my $exit = check_quiet_run("$script --gff $input -o $output");
    is($exit, 0, 'conversion succeeds with top-feature-only sequences');
    open my $fh, '<', $output or die "Cannot open $output: $!";
    my @features = grep { !/^#/ && /\S/ } <$fh>;
    close $fh;
    my @seq_types = map { my @fields = split /\t/; "$fields[0]:$fields[2]" } @features;
    is_deeply(\@seq_types, [
        'chr1:region', 'chr1:biological_region', 'chr1:gene', 'chr1:mRNA', 'chr1:exon',
        'chr2:biological_region', 'chr2:biological_region', 'chr3:region',
    ], 'all top features are printed once, before other features on each sequence');
    my @ids = map { /\bID=([^;\s]+)/ ? $1 : () } @features;
    is_deeply(\@ids, [qw(region1 shared gene1 transcript1 exon1 isolated1 isolated2 region3)],
        'distinct top feature IDs are retained');
}

{
    my $dir = setup_tempdir();
    my $input = catfile($dir, 'only-top.gff');
    my $output = catfile($dir, 'only-top-out.gff');
    open my $in, '>', $input or die "Cannot open $input: $!";
    print $in "##gff-version 3\n",
        "chr1\t.\tbiological_region\t1\t10\t.\t.\t.\tName=first\n",
        "chr2\t.\tbiological_region\t2\t20\t.\t.\t.\tName=second\n";
    close $in;
    my $exit = check_quiet_run("$script --gff $input -o $output");
    is($exit, 0, 'conversion succeeds when input contains only top features');
    open my $out, '<', $output or die "Cannot open $output: $!";
    my @features = grep { !/^#/ && /\S/ } <$out>;
    close $out;
    my @sequences = map { (split /\t/)[0] } @features;
    is_deeply(\@sequences, [qw(chr1 chr2)], 'top-only input without IDs retains both sequences');
}

for my $cpu (0, 2) {
    my $dir = setup_tempdir();
    my $input = catfile($Bin, 'in', 'idless_duplicates.gff');
    my $output = catfile($dir, "idless-$cpu.gff");
    my $exit = check_quiet_run("$script --gff $input -o $output --cpu $cpu --minimum_chunk_size 1");
    is($exit, 0, "ID-less duplicate conversion succeeds with cpu=$cpu");
    open my $fh, '<', $output or die "Cannot open $output: $!";
    my @features = grep { !/^#/ && /\S/ } <$fh>;
    close $fh;
    my @types = map { my @fields = split /\t/; "$fields[0]:$fields[2]" } @features;
    is(scalar(grep { $_ eq 'chr1:biological_region' } @types), 4,
        "only exact ID-less top-feature duplicates are removed with cpu=$cpu");
    is(scalar(grep { $_ eq 'chr2:biological_region' } @types), 1,
        "identical features on different sequences are retained with cpu=$cpu");
    is(scalar(grep { $_ eq 'chr1:repeat_region' } @types), 1,
        "ID-less standalone duplicates are removed with cpu=$cpu");
    is(scalar(grep { $_ eq 'chr1:mRNA' } @types), 1,
        "ID-less transcript duplicates are removed with cpu=$cpu");
    is(scalar(grep { $_ eq 'chr1:exon' } @types), 1,
        "ID-less exon duplicates are removed with cpu=$cpu");
}

{
    my $dir = setup_tempdir();
    my $input = catfile($dir, 'interleaved.gff');
    my $output = catfile($dir, 'interleaved-out.gff');
    open my $fh, '>', $input or die "Cannot open $input: $!";
    print $fh "##gff-version 3\n",
        "chr0\t.\tregion\t1\t10\t.\t.\t.\tName=zero\n",
        "chr1\t.\tregion\t1\t10\t.\t.\t.\tName=one\n",
        "chr2\t.\tregion\t1\t10\t.\t.\t.\tName=two\n",
        "chr1\t.\tregion\t1\t10\t.\t.\t.\tName=one\n";
    close $fh;
    my $exit = check_quiet_run("$script --gff $input -o $output --cpu 2 --minimum_chunk_size 2");
    is($exit, 0, 'interleaved sequences can be parsed in parallel');
    open my $out, '<', $output or die "Cannot open $output: $!";
    my @features = grep { !/^#/ && /\S/ } <$out>;
    close $out;
    my @sequences = map { (split /\t/)[0] } @features;
    is_deeply(\@sequences, [qw(chr0 chr1 chr2)],
        'interleaved duplicates are removed even when sequences share a chunk');
}

done_testing();
