# Contributing to ncrystal-geant4

Contributions to ncrystal-geant4 are very welcome, whether they are questions,
bug reports, documentation fixes, or code. Everyone taking part is expected to
follow our [code of conduct](CODE_OF_CONDUCT.md).

## Questions, bugs, and ideas

Please ask questions in the [Q&A
section](https://github.com/mctools/ncrystal/discussions/categories/q-a) of the
NCrystal Discussions forum, and report bugs and feature requests in the [issue
tracker](https://github.com/mctools/ncrystal-geant4/issues). Before starting on
a larger change, please open an issue or a discussion first, so we can agree on
the approach.

## Pull requests

- Base pull requests on the `main` branch.
- Keep each pull request to one topic, and add tests where it makes sense.

All contributions are included under the same [Apache 2.0 license](LICENSE) as
the rest of ncrystal-geant4.

## Developer tools and tests

Before committing, please run:

- `./devel/bin/ncg4devtool --check`: static checks of the code (it needs
  `ruff`),
- `./tests/run_tests.py`: the tests, which build a test application against
  the installed ncrystal-geant4. So first install it (`pip install .`) in an
  environment with Geant4 and NCrystal, for instance a conda environment like
  the one used by the CI (`.github/resources/condancg4.yml`, with `geant4`
  added).

## AI-assisted contributions

Contributions made with the help of AI tools are welcome, but commits and pull
requests must be authored by people, not by agent or bot accounts. The author is
responsible for the contribution, and must understand and have tested it.
Please do not use `Co-Authored-By` lines or "Generated with" lines in commits
with AI tools, use `Assisted-by` instead, for example:

```
Assisted-by: claude-code:claude-opus-5.5
```
