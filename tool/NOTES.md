# Kestrel Mapper

## Algorithm

Kestrel Mapper is an original CPU seed-and-vote mapper. It reads the FASTA reference and builds a sorted compact index of canonical two-bit k-mers selected as minimizers. The index stores contig, position and orientation; lookup uses binary-search ranges, avoiding a per-k-mer hash-table allocation. Illumina uses 19-mers and queries every valid read k-mer. ONT uses 15-mers and HiFi uses 17-mers; long-read queries use the same minimizer rule as the reference.

For Illumina, each seed votes for a contig, strand and a 12-base diagonal bin. The strongest bins are refined by a short local start search using base matches. For long reads, seed hits vote in 128-base diagonal bins, which tolerates cumulative insertion/deletion drift; the strongest chain-like diagonal gives the primary placement. A simple positive-length `M` CIGAR is emitted because placement scoring uses the reference span and does not require indel reconstruction. Reverse-strand reads are represented with SAM flag 0x10.

Paired reads are mapped independently and then tested for a same-contig, opposite-strand fragment-compatible placement. That evidence can select a near-tied alternative and sets 0x2 on both records when the pair is compatible. MAPQ is derived from the vote/alignment score gap to the next non-local candidate, capped at 60, with a small support and proper-pair bonus. No GPU is used.

## Workflow

`run.sh <ref.fa> <manifest.tsv> <out.sam> <threads>` invokes `mapper_bin`; if needed, `build.sh` compiles `mapper.cpp` into `mapper_bin` inside this directory. The executable parses the manifest, reads the named FASTA, builds the in-memory minimizer index, streams gzipped FASTQ through Python's standard-library `gzip` module, maps reads, and writes SAM to the requested output path. The actual source files are `mapper.cpp`, `build.sh`, and `run.sh`; metadata is in `tool.json`.

## References

The implementation was guided by the general seed-and-extend/minimizer ideas described in Li, “Minimap2: pairwise alignment for nucleotide sequences,” Bioinformatics 2018, doi:10.1093/bioinformatics/bty191. No source code from another mapper was used or included.

## Development results

Measured on the supplied `../dev/mini` data only. Commands used:

    chmod +x mapper/build.sh mapper/run.sh
    mapper/build.sh
    /usr/bin/time -f 'wall %e maxrss %M' mapper/run.sh ../dev/mini/ref.fa ../dev/mini/manifest.tsv final.sam 8
    python3 -c "import sys; sys.path.insert(0, '..'); import score; print(score.score_run('../dev/mini', 'final.sam', '../dev/mini', 0))"

The final measured run took 37.17 seconds wall time and 154304 KiB maximum resident set size. The scorer reported `f1=0.9652442075`, precision `0.9895266237`, recall `0.942125`, wrong-at-MAPQ>=30 `0.0376824565`, mapped fraction `0.9978316667`, pair-correct fraction `0.9373466667`, and best MAPQ threshold 10. The output had zero duplicate and zero unknown records. These measurements use only the supplied development data; hidden data and long-read development accuracy were not measured.

## Limits

The mapper is CPU-only. The reported CIGAR is intentionally coarse and the diagonal method can lose sensitivity in highly repetitive sequence, for very short noisy reads, or when a long read contains several large rearrangements. Runtime and accuracy on hidden references, ONT, HiFi, and references larger than the supplied development set were not measured in this development session.
