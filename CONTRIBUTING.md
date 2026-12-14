# Contributing

benchsiDE is a single-file application: `index.html` contains all application code and embedded resources. This design keeps the application auditable, portable and free of a build step for users. Contributions must preserve it.

## Requirements for changes

1. **Statistical changes require reference validation.** A change to a statistical routine must include parity evidence against the reference implementation (edgeR or limma in R, or scipy or statsmodels), and the embedded self-test references must be regenerated if they are affected. Changes to numerical output without updated validation are not merged.
2. **Tests must pass in all three browser engines** (`npm test` runs Chromium, Firefox and WebKit), **and the engine checks must pass** (`python3 tests/engine/run_checks.py`, on macOS). A new feature comes with an engine check that fails on the previous build.
3. **No new network dependencies.** The offline build must remain functional without network access.
4. **Documentation moves with the code.** Update `docs/user-guide.md`, the relevant `wiki/` pages and the methods text (including citations) in the same pull request as the feature.
5. **Exports carry no interface text.** Exported figures must not contain on-screen instructions or hyperlinks.
6. **Embedded tables are rebuilt by script.** Annotation, ortholog tables and derived gene-set libraries are produced by `scripts/build_orthology.py` from their sources; do not edit them by hand, and record the source and its terms in `THIRD_PARTY_NOTICES.md`.
7. **No user data in the repository.** Tests use public or synthetic data.

## Development

Open `index.html` directly; no build step is required. `scripts/build_offline.py` and `scripts/build_guide.py` produce the files in `dist/`. PptxGenJS (the PowerPoint and zip writer) is embedded in `index.html` between two marker comments; `scripts/embed_pptxgen.py` replaces it from the npm bundle and checks its checksum. The DESeq2 routines are in `index.html` between the comments `BEGIN DESeq2 engine` and `END DESeq2 engine`, as one self-contained block; a change there must keep the 36 DESeq2 checks of the external validation passing, and a change of the transcribed DESeq2 version needs new reference values from `validation/reference.R`. The Playwright suite in `tests/` and the engine checks in `tests/engine/` are the required checks for pull requests.

## Reporting a numerical discrepancy

Run **Validate statistics**, download the evidence file, and attach it to an issue together with the browser and operating system.

## License

benchsiDE is released under GPL-3.0-or-later. By contributing you agree that your contribution is released under the same license. Code adapted from another project must come from a GPL-compatible source and be listed in `THIRD_PARTY_NOTICES.md`.
