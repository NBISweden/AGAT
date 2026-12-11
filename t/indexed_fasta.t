use strict;
use warnings;
use Test::More;
use File::Spec;
use File::Temp;
use AGAT::Utilities qw(open_indexed_fasta);

my $dir = File::Temp->newdir(CLEANUP => 1);
my $number = 0;

sub fasta_file {
    my ($contents) = @_;
    my $path = File::Spec->catfile("$dir", ++$number . '.fa');
    open my $fh, '>:raw', $path or die "Cannot write '$path': $!";
    print {$fh} $contents or die "Cannot write '$path': $!";
    close $fh or die "Cannot close '$path': $!";
    return $path;
}

{
    my $path = fasta_file(">one description\nACGT\nTGCA\nAC\n>two\nAAAAAA\nCC\n");
    my ($db, $tempdir) = open_indexed_fasta($path);
    ok(!defined($tempdir), 'normally wrapped records are not copied');
    is($db->seq('one', 3, 10), 'GTTGCAAC', 'directly indexed subsequence');
    is($db->header('one'), 'one description', 'directly indexed header');
    is($db->seq('two'), 'AAAAAACC', 'different record widths work');
}

{
    my $sequence = ('ACGTTGCA' x 17000) . 'GATC';
    my $path = fasta_file(">long description\n$sequence\n>short\nACGT\n");
    my ($db, $tempdir) = open_indexed_fasta($path);
    ok(defined($tempdir), 'oversized early record is rewrapped');
    ok(-d "$tempdir", 'temporary directory exists while database is in use');
    is($db->header('long'), 'long description', 'long record header is preserved');
    is($db->seq('long'), $sequence, 'long record is preserved');
    is($db->seq('long', 65520, 65600), substr($sequence, 65519, 81),
        'subsequence across original and new line boundaries is correct');
    is($db->seq('short'), 'ACGT', 'later record is preserved');
    my $temp_path = "$tempdir";
    undef $db;
    undef $tempdir;
    ok(!-e $temp_path, 'temporary FASTA and index are removed');
}

{
    my $within_limit = 'A' x 65534;
    my $over_limit = 'C' x 65535;
    my ($db, $tempdir) = open_indexed_fasta(fasta_file(">ok\n$within_limit\n"));
    ok(!defined($tempdir), '65535-byte line including newline is accepted');
    is($db->seq('ok', 65530, 65534), 'AAAAA', 'boundary line is indexed correctly');
    ($db, $tempdir) = open_indexed_fasta(fasta_file(">long\n$over_limit\n"));
    ok(defined($tempdir), '65536-byte line including newline is rewrapped');
    is($db->seq('long'), $over_limit, 'boundary rewrap preserves sequence');
}

for my $case (
    [ "ACGT\nAC\nTTTT\n", 'ACGTACTTTT', 'short intermediate line' ],
    [ "ACGT\nACGTAA\n", 'ACGTACGTAA', 'long final line' ],
    [ "ACGT\r\nACGT\nAC", 'ACGTACGTAC', 'mixed endings and missing final newline' ],
    [ "ACGT\n\nTGCA\n", 'ACGTTGCA', 'blank sequence line' ],
    [ "ACGT\n  \t\nTGCA\n", 'ACGTTGCA', 'whitespace-only sequence line' ],
    [ "ACGT\n" . (' ' x 140000) . "\nTGCA\n", 'ACGTTGCA', 'long whitespace-only line' ],
) {
    my ($lines, $expected, $label) = @$case;
    my ($db, $tempdir) = open_indexed_fasta(fasta_file(">seq detail\n$lines"));
    ok(defined($tempdir), "$label is rewrapped");
    is($db->seq('seq'), $expected, "$label preserves indexed sequence");
    is($db->header('seq'), 'seq detail', "$label preserves header");
}

{
    my $sequence = ('ACGT' x 32766) . 'A';
    my $path = fasta_file(">seq\r\n$sequence\r\n>next\r\nTGCA\r\n");
    my ($db, $tempdir) = open_indexed_fasta($path);
    ok(defined($tempdir), 'long CRLF line is rewrapped across a read boundary');
    is($db->seq('seq'), $sequence, 'split CRLF does not introduce a carriage return');
    is($db->seq('next'), 'TGCA', 'record following a split CRLF is preserved');
}

{
    my ($db1, $temp1) = open_indexed_fasta(fasta_file(">one\n" . ('A' x 65535) . "\n"));
    my ($db2, $temp2) = open_indexed_fasta(fasta_file(">two\n" . ('C' x 65535) . "\n"));
    isnt("$temp1", "$temp2", 'separate databases use separate temporary directories');
    undef $db1;
    undef $temp1;
    is($db2->seq('two', 65530, 65535), 'CCCCCC', 'second database survives first cleanup');
}

{
    my $path = fasta_file(">crlf\r\nACGT\r\nTGCA\r\nAC\r\n");
    my ($db, $tempdir) = open_indexed_fasta($path);
    ok(!defined($tempdir), 'consistent CRLF input is not copied');
    is($db->seq('crlf'), 'ACGTTGCAAC', 'CRLF sequence is indexed correctly');
}

{
    my $path = fasta_file('>' . ('h' x 65535) . "\nACGT\n");
    my $ok = eval { my ($db, $tempdir) = open_indexed_fasta($path); 1 };
    ok(!$ok, 'oversized header fails explicitly');
    like($@, qr/FASTA header.*65535-byte limit/, 'oversized header explains the limit');
}

{
    my $path = fasta_file(">seq\nACGT\n");
    my $ok = eval { my $db = open_indexed_fasta($path); 1 };
    ok(!$ok, 'scalar context is rejected to prevent losing the temporary-directory guard');
    like($@, qr/requires two return values/, 'scalar-context failure explains the guard');
}

done_testing();
