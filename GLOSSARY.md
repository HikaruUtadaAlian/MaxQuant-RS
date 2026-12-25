# MaxQuant-RS Domain Glossary

- **Protein Arena**: A single contiguous byte buffer holding all target, contaminant (`CON__`), and reverted decoy (`REV__`) protein amino-acid sequences, indexed by `ProteinId` and byte range.
- **Revert Decoy**: A synthetic negative-control protein sequence created by reversing a target protein sequence and swapping each special cleavage residue (`K` or `R`) with its immediately preceding residue.
- **Peptide Span**: A fixed-width slice descriptor `(ProteinId, start_offset, length, missed_cleavages)` referencing an enzymatically cleaved peptide inside the Protein Arena without copying its characters.
- **Modification State**: A compact representation of which variable modifications and isobaric labels occupy specific residue offsets or termini of a Peptide Span, together with its exact monoisotopic neutral mass.
- **Isobaric Base Label**: An amine-reactive quantification tag (such as `TMT6plex` or `TMTpro`) applied by default to every unmodified Lysine and free peptide N-terminus, but displaced whenever a variable acylation occupies that site.
- **Deisotoped Peak List**: A centroided MS2 spectrum filtered to `TopX` peaks per `100 Da` window after collapsing C13 isotope envelopes (using sulfur-shift tolerance) and shifting multiply charged fragment envelopes to singly charged `MH+` mass.
- **Andromeda Score**: `-10 * log10(P)`, where `P` is the cumulative binomial probability of observing at least `k` theoretical fragment matches out of `n` theoretical ions at random peak density `q / 100`, maximized over intensity rank cutoff `q in 1..=TopX`.
- **Lossless Fragment Index**: An inverted lookup mapping quantized theoretical fragment-ion mass bins to candidate Modification States so zero-match (`k = 0`) candidates are skipped without altering any `k >= 1` Andromeda Score.
- **Site Localization Probability**: The normalized likelihood (`10^(Score_perm / 10)` divided by the sum over all positional permutations) that a modification resides on a specific amino-acid position within an identified peptide.
- **Class I Modification Site**: A non-decoy, non-contaminant modified residue passing `1%` Site FDR with `Localization prob >= 0.75`.
- **31-mer Sequence Window**: The 31-character amino-acid context (`-15` to `+15` around the modified residue, padded with `_` beyond protein N- or C-termini) used for cross-version and cross-database site matching.
