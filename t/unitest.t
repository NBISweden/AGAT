#!/usr/bin/env perl

use strict;
use warnings;
use Test::More;
use Bio::Tools::GFF;
use Bio::SeqFeature::Generic;
use AGAT::AGAT;
use AGAT::OmniscientTool;
use FindBin qw($Bin);
use lib "$Bin/lib";
use File::Spec::Functions qw(catfile);
use AGAT::TestUtilities qw(setup_tempdir check_diff script_prefix);

=head1 DESCRIPTION

Test to verify independent functions

=cut

# Check if has to be run in Devel::Cover or not
my $script_prefix = script_prefix();


# remove config in local folder if exists
my $config="agat_config.yaml";
unlink $config;

my $dir = setup_tempdir();

# get standard config
initialize_agat({ shared_opts => { progress_bar => 0, verbose => 0, log => 0} });

# Get one omnisceint to work with
my ($hash_omniscient, $hash_mRNAGeneLink) = slurp_gff3_file_JD({ input => catfile($Bin, 'script_sp', 'in', '1.gff'),
                                                                config => $config
                                                                });

#run remove_omniscient_elements_from_level1_id_list test
my $nb_gene2 = scalar keys %{$hash_omniscient->{"level1"}{"gene"}};
remove_omniscient_elements_from_level1_id_list($hash_omniscient,["gene:os01g0100200"]);
my $nb_gene3 = scalar keys %{$hash_omniscient->{"level1"}{"gene"}};
ok(  $nb_gene2 != $nb_gene3, "remove_omniscient_elements_from_level1_id_list");


#run remove_omniscient_elements_from_level2_feature_list test
my $feature2 = @{$hash_omniscient->{"level2"}{"mrna"}{"gene:os01g0100100"}}[0];
remove_omniscient_elements_from_level2_feature_list($hash_omniscient, [$feature2]);
my $nb_gene4 = scalar keys %{$hash_omniscient->{"level1"}{"gene"}};
ok(  $nb_gene3 != $nb_gene4, "remove_omniscient_elements_from_level2_feature_list");

# run group_features_from_omniscient test
ok(  group_features_from_omniscient($hash_omniscient), "group_features_from_omniscient");


# run group_l1IDs_from_omniscient test
ok( group_l1IDs_from_omniscient($hash_omniscient), "group_l1IDs_from_omniscient");

# run get_longest_cds_start_end
ok( get_longest_cds_start_end($hash_omniscient,"gene:os01g0100466"), "get_longest_cds_start_end");


# run create_omniscient
my $feature1 = $hash_omniscient->{"level1"}{"gene"}{"gene:os01g0100500"};
$feature2 = @{$hash_omniscient->{"level2"}{"mrna"}{"gene:os01g0100500"}}[0];
my $l2_ID = lc($feature2->_tag_value("ID"));
my $feature3 = @{$hash_omniscient->{"level3"}{"cds"}{$l2_ID}}[0];
ok( create_omniscient([$feature1], [$feature2], [$feature3]), "create_omniscient");

# run get_feature_l2_from_id_l2_l1
my $l1_ID = lc($feature1->_tag_value("ID"));
ok( get_feature_l2_from_id_l2_l1($hash_omniscient, $l2_ID, $l1_ID), "get_feature_l2_from_id_l2_l1");

# run location_overlap_update
ok(  location_overlap_update(["locA",100,200],["locB",150,300]), "location_overlap_update");

# run check_record_positions
ok( check_record_positions($hash_omniscient, $l1_ID), "check_record_positions");

# run l1_has_l3_type
ok( l1_has_l3_type ($hash_omniscient, $feature1, "cds", undef), "l1_has_l3_type");

# run l2_has_cds
ok( l2_has_cds ($hash_omniscient, $feature2), "l2_has_cds");

# run get_cds_from_l2
ok( get_cds_from_l2 ($hash_omniscient, $feature2), "get_cds_from_l2");

# run l2_has_cds
ok( l2_has_cds ($hash_omniscient, $feature2), "l2_has_cds");

# run check_if_feature_overlap
ok( check_features_overlap($feature1, $feature2), "check_features_overlap");

# run is_single_exon_gene
$feature1 = $hash_omniscient->{"level1"}{"gene"}{"gene:os01g0100650"};
ok( is_single_exon_gene($hash_omniscient, $feature1), "is_single_exon_gene");

# run check_level1_positions
{
    my $parent = Bio::SeqFeature::Generic->new(
        -seq_id => 'chr1', -primary_tag => 'gene', -start => 10, -end => 100,
        -tag => { ID => 'parent' },
    );
    my $other_child = Bio::SeqFeature::Generic->new(
        -seq_id => 'chr2', -primary_tag => 'mRNA', -start => 1, -end => 200,
        -tag => { ID => 'other', Parent => 'parent' },
    );
    my $same_child = Bio::SeqFeature::Generic->new(
        -seq_id => 'chr1', -primary_tag => 'transcript', -start => 20, -end => 80,
        -tag => { ID => 'same', Parent => 'parent' },
    );
    my $omni = { level2 => { mrna => { parent => [$other_child] } } };
    my $warnings = '';
    {
        local $SIG{__WARN__} = sub { $warnings .= shift };
        ok(!check_level1_positions({ omniscient => $omni, feature => $parent }),
           'parent with only mismatched children is not modified');
    }
    is_deeply([$parent->start, $parent->end], [10, 100], 'parent coordinates remain unchanged');
    like($warnings, qr/Level2 feature 'other'.*'chr2'.*parent 'parent'.*'chr1'/,
         'warning identifies the child and parent sequences');
    unlike($warnings, qr/uninitialized/, 'mismatched children do not cause uninitialized warnings');

    $omni->{level2}{transcript}{parent} = [$same_child];
    $warnings = '';
    {
        local $SIG{__WARN__} = sub { $warnings .= shift };
        ok(check_level1_positions({ omniscient => $omni, feature => $parent }),
           'matching children can still update the parent');
    }
    is_deeply([$parent->start, $parent->end], [20, 80], 'only matching children determine coordinates');
    unlike($warnings, qr/uninitialized/, 'mixed child sequences do not cause uninitialized warnings');
}

{
    package Local::FeatureWriter;
    sub write_feature {
        my ($self, @features) = @_;
        push @{$self->{features}}, map { $_->seq_id . ':' . $_->_tag_value('ID') } @features;
    }
}

{
    my ($omni) = slurp_gff3_file_JD({
        input => catfile($Bin, 'script_sp', 'in', 'topfeatures_only_seq.gff'),
    });
    no warnings 'redefine';
    local *AGAT::OmniscientO::write_fasta = sub { push @{$_[0]->{features}}, 'FASTA' };

    my $filtered = bless { _first => 0, features => [] }, 'Local::FeatureWriter';
    print_omniscient_from_level1_id_list({
        omniscient => $omni, output => $filtered,
        level_id_list => ['shared', 'isolated1'],
    });
    is_deeply($filtered->{features}, ['chr1:shared', 'chr2:isolated1', 'FASTA'],
        'filtered output includes selected top-only sequences and respects the ID filter');

    my $match = bless { _first => 0, features => [] }, 'Local::FeatureWriter';
    print_omniscient_as_match({ omniscient => $omni, output => $match });
    my @top = grep { /:(?:region1|shared|isolated1|isolated2|region3)$/ } @{$match->{features}};
    is_deeply(\@top, [
        'chr1:region1', 'chr1:shared', 'chr2:isolated1', 'chr2:isolated2', 'chr3:region3',
    ], 'match output includes top features from every sequence once');
    is($match->{features}[-1], 'FASTA', 'match output flushes features before FASTA');
}

{
    my $parser = AGAT::BioperlGFF->new(-gff_version => 3);
    my (%omni, %duplicates, %locus, %sequential, %attached, %seen);
    my @state = (undef, undef, undef, undef, undef, undef);
    my @records = (
        "chr1\t.\tmRNA\t10\t20\t.\t+\t.\tParent=gene1;Name=a",
        "chr1\t.\tmRNA\t10\t20\t.\t+\t.\tName=a;Parent=gene1",
        "chr1\t.\tmRNA\t10\t20\t.\t+\t.\tParent=gene1;Name=b",
        "chr1\t.\tmRNA\t10\t20\t.\t+\t.\tParent=gene2;Name=a",
        "chr1\t.\texon\t10\t20\t1\t+\t.\tParent=tx1;Name=a",
        "chr1\t.\texon\t10\t20\t1\t+\t.\tParent=tx1;Name=a",
        "chr1\t.\texon\t10\t20\t2\t+\t.\tParent=tx1;Name=a",
        "chr1\t.\texon\t10\t20\t1\t+\t.\tParent=tx2;Name=a",
    );
    {
        local $SIG{__WARN__} = sub {};
        for my $record (@records) {
            my $feature = AGAT::SeqFeatureLite->new();
            $parser->from_gff_string($feature, $record);
            @state = AGAT::OmniscientI::manage_one_feature(
                {}, $feature, \%omni, \%duplicates, \%locus, \%sequential, \%attached,
                @state, \%seen,
            );
        }
    }
    is(scalar @{$omni{level2}{mrna}{gene1}}, 2, 'ID-less transcripts with different attributes are retained');
    is(scalar @{$omni{level2}{mrna}{gene2}}, 1, 'ID-less transcripts with different parents are retained');
    is(scalar @{$omni{level3}{exon}{tx1}}, 2, 'ID-less exons with different scores are retained');
    is(scalar @{$omni{level3}{exon}{tx2}}, 1, 'ID-less exons with different parents are retained');
    is(scalar(keys %{$duplicates{level2}{mrna}}), 1, 'duplicate transcripts are reported');
    is(scalar(keys %{$duplicates{level3}{exon}}), 1, 'duplicate exons are reported');
}

{
    my $parser = AGAT::BioperlGFF->new(-gff_version => 3);
    my (%omni, %duplicates, %locus, %sequential, %attached, %seen);
    my @state = (undef, undef, undef, undef, undef, undef);
    my @records = (
        "chr1\t.\tgene\t10\t20\t.\t+\t.\tID=g1",
        "chr1\t.\tmRNA\t10\t20\t.\t+\t.\tName=transcript",
        "chr1\t.\tmRNA\t10\t20\t.\t+\t.\tName=transcript",
        "chr1\t.\tgene\t10\t20\t.\t+\t.\tID=g2",
        "chr1\t.\tmRNA\t10\t20\t.\t+\t.\tName=transcript",
    );
    {
        local $SIG{__WARN__} = sub {};
        for my $record (@records) {
            my $feature = AGAT::SeqFeatureLite->new();
            $parser->from_gff_string($feature, $record);
            @state = AGAT::OmniscientI::manage_one_feature(
                {}, $feature, \%omni, \%duplicates, \%locus, \%sequential, \%attached,
                @state, \%seen,
            );
        }
    }
    is(scalar @{$omni{level2}{mrna}{g1}}, 1, 'identical parentless transcripts under one gene are deduplicated');
    is(scalar @{$omni{level2}{mrna}{g2}}, 1, 'identical parentless transcripts under different genes are retained');
}

done_testing();
