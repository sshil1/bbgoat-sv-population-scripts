# bbgoat-sv-population-scripts

Population-analysis scripts (Gates 1-5) for the manuscript "Population-scale genotyping of structural variants in the Black Bengal goat from low-depth short-read sequencing".

- Reference: ARS1.2 (GCF_001704415.2), RefSeq Annotation Release 102.
- Companion repositories: github.com/sshil1/bbgoat-sv-scripts (catalogue construction) and github.com/sshil1/bbgoat-hifi-sv-shortread-genotyping (96-locus pilot).
- `scripts/`: copied unchanged from the analysis server. `SHA256SUMS.txt` lists their checksums.
- `tests/smoke.sh`: syntax checks only. It does not test the analysis.

## Limits
Paths are as run on one server and are not portable without editing. No sequence data, genotypes, sample names, farmer or owner details are included. Reads are in NCBI SRA under PRJNA1502507 (22 deep animals); the remaining accessions are listed in the manuscript.

Licence: MIT.
