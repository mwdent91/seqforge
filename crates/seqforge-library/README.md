# seqforge-library

The headless engine behind **Tools → Library Generator…**. No GUI types; the wizard
(`crates/seqforge-app/src/library_wizard`) is a thin shell over it.

- **Library types**: point mutation (a residue list per position; combinatorial or single-mutant) and
  site saturation (an IUPAC triplet per position: NNK, NNS, NNN, NDT, DBK, NNT, or custom).
- **Outputs**: one degenerate sequence (`.sfdna`, with a feature on every degenerate codon and the parent
  carried as a qualifier), or every sequence as multi-FASTA (optionally `.fasta.gz`). Both write
  `<name>_stats.txt` and `<name>_stats.json` (schema `seqforge.library.stats`, `schema_version` 1).
- **A single-mutant library is always a full library**: one degenerate sequence cannot hold single mutants.
- **Reproducibility**: all randomness comes from one seeded generator (xoshiro256**); same seed and inputs
  give a byte-identical library on every platform. The seed is recorded in the output.
- **Enzymes**: only codons the builder chose are repaired; template codons are never changed. Sites that
  cannot be avoided, and sites already in the template, are listed in the statistics. A degenerate library
  lists the sites that *could* arise in some members.
- A minus-frame or reverse-strand CDS template is written on its coding strand.

## Tests

`cargo test -p seqforge-library` — unit tests, golden files (`tests/golden`, regenerate with
`UPDATE_GOLDEN=1`), and a check that no GUI crate is a dependency.

`cargo test --release -p seqforge-library --lib million -- --ignored --nocapture` writes a 1,048,576-sequence
library (set `SFLIB_SITES=6` for 16.7 million) and checks the 200k sequences/second budget.
