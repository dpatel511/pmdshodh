# Contributing to pmdshodh

Bug reports, questions, ideas and pull requests are welcome.

## Report a bug or ask a question

- **Bug:** use the [bug report form](https://github.com/dpatel511/pmdshodh/issues/new?template=bug_report.yml). The command and the version matter most. A score that looks wrong is a bug too: give the read and the score you expected.
- **Question or idea:** open a [blank issue](https://github.com/dpatel511/pmdshodh/issues/new).
- Issues are public. Do not post data you may not share.

## Before you write code

For anything larger than a small fix, open an issue first, so we can agree on the change before you spend time on it. [docs/roadmap.md](docs/roadmap.md) shows what is planned, and [docs/design.md](docs/design.md) explains why things work as they do.

pmdshodh scores and filters reads by ancient DNA damage, and summarises that damage. It does not classify species, estimate contamination, call genotypes or rescale base qualities.

## Build and test

You need Rust 1.91 or newer.

```bash
git clone https://github.com/dpatel511/pmdshodh.git
cd pmdshodh
cargo build --release
cargo fmt --check
cargo clippy --all-targets -- -D warnings
cargo test
```

CI runs the last three on Linux and macOS, and the tests with Rust 1.91. The tests need neither PMDtools nor samtools.

If you change how input files are read, also run the matching fuzz target in `fuzz/` for a few minutes. This needs nightly Rust and [cargo-fuzz](https://github.com/rust-fuzz/cargo-fuzz):

```bash
cargo +nightly fuzz run alignment -- -max_total_time=300
```

## Rules for changes

- **Do not copy PMDtools code.** PMDtools is under GPL-3.0 and pmdshodh under MIT. pmdshodh was written from the paper and from how PMDtools behaves when run, without reading its source. Please do not copy, translate or quote PMDtools code in a pull request or an issue. Running PMDtools and comparing the results is fine.
- **Scores do not change silently.** By default, scores follow PMDtools 0.60's model with its known errors fixed. `--pmdtools-compat` reproduces PMDtools, errors included. A change to any score needs an issue first, a test that shows the old and new value, and an entry in the changelog.
- **Results do not depend on `-@`.** Output must be the same with any number of threads.
- **No read is dropped silently.** Every skipped read is counted by reason in the summary.
- **The JSON summary is frozen.** See the [compatibility rules](README.md#compatibility-of-the-json-run-summary) before you add or change a field.

## Pull requests

- Keep each pull request to one topic, and name the issue it belongs to.
- Add a test. For a bug, it should fail without the fix.
- If users will notice the change, add a line under **Unreleased** in [CHANGELOG.md](CHANGELOG.md), and update the README or the [user guide](docs/user-guide.md).
- For a claim about speed, give the commands, the input and the times before and after.

By contributing, you agree that your work is released under the [MIT License](LICENSE).
