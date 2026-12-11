# agat_convert_minimap2_bam2gff.pl

## DESCRIPTION

The script converts output from minimap2 (bam or sam) into GFF file.

SAM version 1.3 introduced the extended CIGAR operations `=` (sequence match)
and `X` (sequence mismatch). `M` represents an aligned base that may be either
a match or a mismatch. For example, `9=1X` and `10M` cover the same alignment
coordinates, but only the former identifies the mismatch. This script accepts
all three operations in SAM and BAM input, regardless of the optional `@HD VN`
version header; no CIGAR conversion is needed. Alignment identity and filtering
use the `NM` tag, not the `X` operations; if `NM` is absent, zero differences
are assumed. See the [SAM specification](https://samtools.github.io/hts-specs/SAMv1.pdf).

To get bam from minimap2 use the following command:  

minimap2 -ax splice:hq genome.fa Asecodes_parviclava.nucest.fa | samtools sort -O BAM -o output.bam  

To use bam with this script you will need samtools in your path.

## SYNOPSIS

```
agat_convert_minimap2_bam2gff.pl -i infile.bam [ -o outfile ]
agat_convert_minimap2_bam2gff.pl -i infile.sam [ -o outfile ]
agat_convert_minimap2_bam2gff.pl --help
```

## OPTIONS

- **-i** or **--input**

    Input file in sam (.sam extension) or bam (.bam extension) format.

- **-b** or **--bam**

    To force to use the input file as sam file.

- **-s** or **--sam**

    To force to use the input file as sam file.

- **-o**, **--out** or **--output**

    Output GFF file.  If no output file is specified, the output will be
    written to STDOUT.

- **-c** or **--config**

    String - Input agat config file. By default AGAT takes as input agat_config.yaml file from the working directory if any,
    otherwise it takes the orignal agat_config.yaml shipped with AGAT. To get the agat_config.yaml locally type: "agat config --expose".
    The --config option gives you the possibility to use your own AGAT config file (located elsewhere or named differently).

- **-h** or **--help**

    Display this helpful text.

