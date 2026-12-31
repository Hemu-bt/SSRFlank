# SSRFlank

**From MISA to Primer3: SSR primer design input for large genomes**

SSRFlank connects MISA and Primer3 for whole genomes. It has two scripts:

| Script | When to use it | What it does |
|---|---|---|
| `ssrflank.pl` | After MISA, before Primer3 | Cuts out each SSR (microsatellite) with its flanking sequence and writes a small Primer3 input file |
| `ssrflank_table.pl` | After Primer3 | Turns the Primer3 output into a table of primers with their positions on the genome |

**Author:** Dr. Himanshu Dubey, CSB-ISBR

**Based on the work of:** Thomas Thiel (original scripts) and Matt Gitzendanner, University
of Florida (Primer3 v2 update). See [Credits](#credits).

---

## Where it fits in the SSR workflow

**SSRFlank is used after SSR identification: just before primer design (step 2) and just
after it (step 4).** It does not find SSRs itself; it needs the result table from MISA.

| Step | Task | Tool | Result |
|---|---|---|---|
| 1 | Identify SSRs in the genome | MISA | `.misa` |
| **2** | **Extract each SSR with its flanks and prepare the primer design input** | **`ssrflank.pl`** | **`.p3in`, `.p3map`, `.exclude`** |
| 3 | Design primers | Primer3 | `.p3out` |
| **4** | **Make the primer table with genomic positions** | **`ssrflank_table.pl`** | **`.results.tsv`, `.failed.tsv`** |
| 5 | Check that primers are unique in the genome | BLAST or in-silico PCR | list of specific primers |
| 6 | Test primers for amplification and polymorphism | Laboratory | SSR markers |

Use it when:

- you search for SSRs in a **whole genome**, or in long scaffolds and chromosomes;
- you want to design primers for **thousands of SSRs** at once;
- you need primer positions **on the genome**.

It also works with short sequences, such as ESTs and transcripts.

---

## Why SSRFlank was needed

[MISA](https://webblast.ipk-gatersleben.de/misa/) finds SSRs, and
[Primer3](https://github.com/primer3-org/primer3) designs primers. Between them, the MISA
results must be converted into Primer3 input: for every SSR, Primer3 needs a sequence and
the position of the SSR within it.

The simplest way is to give Primer3 the complete sequence that contains the SSR. This works
well for short sequences, such as ESTs. **In a whole genome, however, one chromosome can
contain thousands of SSRs, and the complete chromosome would be written again for each of
them.** The input file becomes extremely large, and Primer3 becomes very slow.

**A theoretical example:** a chromosome of 30 MB (30 million bases; 1 base = 1 byte)
contains 1,000 SSRs, each about 20 bases long.

| Sequence written for each SSR | Size for one SSR | Size for all 1,000 SSRs |
|---|---|---|
| The complete chromosome | 30 MB | 1,000 x 30 MB = **30,000 MB (30 GB)** |
| The SSR with 250 bases on each side | 0.52 KB (520 bases) | 1,000 x 0.52 KB = **520 KB (0.52 MB)** |

This is for a single chromosome. A genome has several chromosomes, so the difference for
the whole genome is even larger.

PCR primers for an SSR must lie close to it, so the rest of the chromosome is not needed.
SSRFlank therefore gives Primer3 only the SSR and its flanking sequence.

### What `ssrflank.pl` can do

- Extracts each SSR with a flanking sequence of the length you choose
- Uses a shorter flank near the ends of a sequence
- Lists SSRs that are too close to a sequence end in a separate file
- Marks neighbouring SSRs, so that primers are not placed on them
- Leaves out SSRs that are too long for the PCR product, and records the reason
- Matches sequence names exactly, including FASTA headers that contain spaces
- Can skip mononucleotide SSRs
- Accepts your own Primer3 settings
- Reads plain and compressed (`.gz`) genome files
- Writes a map file with the genomic position of every extracted region

### Why a second script is needed, and how it is useful

Primer3 sees only the extracted regions, so it reports primer positions within each region,
not on the genome. Its output is also a long text file that is difficult to read when there
are thousands of SSRs.

`ssrflank_table.pl` solves both. It combines the Primer3 output with the map file and makes
one clear table:

- One row for each SSR, with its motif, size and position
- Genomic start and end position of every primer
- Sequence, Tm, GC content and length of every primer, and the product size of every pair
- As many primer pairs for each SSR as you ask for
- A separate list of SSRs for which no primers were found

The table opens in Excel, and can be used to order primers or to check them against the
genome.

---

## Requirements

- Perl 5 (no extra modules)
- MISA, to find the SSRs
- Primer3 v2, to design the primers (tested with 2.6.1)
- `gzip`, only if your genome file is compressed

## How to use

**1. Find SSRs with MISA**

```bash
perl misa.pl genome.fa
```

This creates `genome.fa.misa`. With MISA v2.1, `misa.ini` must contain `GFF: false`;
otherwise no `.misa` file is made.

**2. Prepare the Primer3 input with SSRFlank**

```bash
perl ssrflank.pl genome.fa.misa genome.fa
```

**3. Design primers**

```bash
primer3_core < genome.fa.p3in > genome.fa.p3out
```

**4. Make the primer table**

```bash
perl ssrflank_table.pl genome.fa.p3out genome.fa.p3map
```

Your primers are in `genome.fa.results.tsv`, which opens in Excel.

## Options

Run a script without arguments to see its usage.

### `ssrflank.pl`

```
perl ssrflank.pl [options] <misa_file> <genome_fasta> [flank] [min_flank]
```

| Argument or option | Default | Meaning |
|---|---|---|
| `misa_file` | required | Result table from MISA (`.misa`) |
| `genome_fasta` | required | The same genome file that was given to MISA, plain or `.gz` |
| `flank` | 250 | Bases to take on each side of the SSR |
| `min_flank` | 50 | Leave out SSRs with fewer bases than this on either side |
| `--skip-mono` | off | Make no primers for mononucleotide SSRs |
| `--settings FILE` | built-in | Read the Primer3 settings from a file, with one `TAG=value` per line. It replaces all built-in settings and must include `PRIMER_PRODUCT_SIZE_RANGE` and `PRIMER_MIN_SIZE` |

**Examples**

```bash
# 300 bp flanks, at least 60 bp on each side
perl ssrflank.pl genome.fa.misa genome.fa 300 60

# no mononucleotide SSRs
perl ssrflank.pl --skip-mono genome.fa.misa genome.fa

# your own Primer3 settings
perl ssrflank.pl --settings my_settings.txt genome.fa.misa genome.fa
```

### `ssrflank_table.pl`

```
perl ssrflank_table.pl [--pairs N] <primer3_output> <p3map_file>
```

| Argument or option | Default | Meaning |
|---|---|---|
| `primer3_output` | required | Output of Primer3 (`.p3out`) |
| `p3map_file` | required | The `.p3map` file from `ssrflank.pl` |
| `--pairs N` | 3 | Primer pairs to report per SSR. Primer3 designs up to 5 unless told otherwise |

```bash
# all 5 primer pairs of each SSR
perl ssrflank_table.pl --pairs 5 genome.fa.p3out genome.fa.p3map
```

## Output files

| File | Contents |
|---|---|
| **From `ssrflank.pl`** | |
| `genome.fa.p3in` | Input for Primer3 |
| `genome.fa.p3map` | Motif and genomic position of each region |
| `genome.fa.exclude` | SSRs left out, with the reason (`short_flank` or `ssr_too_long`) |
| **From `ssrflank_table.pl`** | |
| `genome.fa.results.tsv` | One row per SSR: ID, motif, position, and for each primer pair the sequences, Tm, GC%, length, genomic start and end, and product size |
| `genome.fa.failed.tsv` | SSRs without primers |

## Limitations

- It does not check whether primers are unique in the genome. Do this afterwards with
  BLAST or in-silico PCR.
- SSRs beside assembly gaps (N) may get no primers.
- The longest sequence of the genome must fit in memory.

## Common problems

| Message or problem | Solution |
|---|---|
| No `.misa` file | Set `GFF: false` in `misa.ini` |
| `SSRs had no matching sequence` | Use the same genome file that was given to MISA |
| Few SSRs get primers | Lower `PRIMER_MIN_GC` (built-in value 40) to 30-35, especially for AT-rich genomes |

## Citation

If you use SSRFlank, please cite this repository and the tools it depends on:

> Dubey H (2026). SSRFlank: genome-scale SSR primer design from MISA to Primer3.
> GitHub repository.

- **MISA:** Thiel T et al. (2003) *Theor Appl Genet* 106:411-422.
  [doi:10.1007/s00122-002-1031-0](https://doi.org/10.1007/s00122-002-1031-0)
- **MISA v2:** Beier S et al. (2017) *Bioinformatics* 33:2583-2585.
  [doi:10.1093/bioinformatics/btx198](https://doi.org/10.1093/bioinformatics/btx198)
- **Primer3:** Untergasser A et al. (2012) *Nucleic Acids Res* 40:e115.
  [doi:10.1093/nar/gks596](https://doi.org/10.1093/nar/gks596)

## Credits

SSRFlank builds on the work of two people, and we gratefully acknowledge both:

- **Thomas Thiel** wrote MISA and the original Perl scripts that connect it to Primer3.
  Both SSRFlank scripts are based on them.
- **Matt Gitzendanner** (University of Florida) updated these scripts in 2015 for the input
  and output format of Primer3 v2. SSRFlank was developed from his versions.

| SSRFlank script | Original script by Thomas Thiel | Version updated by Matt Gitzendanner |
|---|---|---|
| `ssrflank.pl` | `primer3_in.pl` | `p3_in.MAG.pl` |
| `ssrflank_table.pl` | `prim_output.pl` | `p3_out.MAG.pl` |

## Author

Dr. Himanshu Dubey, CSB-ISBR

