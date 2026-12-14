# Terminal damage fixture

`damageprofiler-terminal-damage.bam` contains four synthetic, forward-strand
reads aligned to the bundled `damageprofiler-ref.fa`. Each read is 22 bases
long. At each of positions 602 and 606, one read matches the reference and one
has a C>T substitution at its first base and a G>A substitution at its last
base. Thus the expected frequency at terminal position 1 is 0.5 at both ends;
positions 2 through 5 have no substitutions.

The BAM was generated with samtools 1.25, without adding a program header:

```sh
samtools view --no-PG -b -o damageprofiler-terminal-damage.bam terminal-damage.sam
```

The complete synthetic SAM source is:

```sam
@HD	VN:1.6	SO:coordinate
@SQ	SN:chr1	LN:1600
control_602	0	chr1	602	60	22M	*	0	0	CGTACGTACGTACGTACGTACG	IIIIIIIIIIIIIIIIIIIIII	NM:i:0	MD:Z:22
damaged_602	0	chr1	602	60	22M	*	0	0	TGTACGTACGTACGTACGTACA	IIIIIIIIIIIIIIIIIIIIII	NM:i:2	MD:Z:0C20G0
damaged_606	0	chr1	606	60	22M	*	0	0	TGTACGTACGTACGTACGTACA	IIIIIIIIIIIIIIIIIIIIII	NM:i:2	MD:Z:0C20G0
control_606	0	chr1	606	60	22M	*	0	0	CGTACGTACGTACGTACGTACG	IIIIIIIIIIIIIIIIIIIIII	NM:i:0	MD:Z:22
```
