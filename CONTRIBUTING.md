# Contributing

Use Python 3.10 or newer. Run the tests from the repository root before opening a pull request.

```powershell
python -B -m unittest discover -s tests -v
```

To run the CI quality checks, install the pinned development tools in a virtual environment.

```powershell
python -m pip install -r requirements-dev.txt
python -m ruff check dna_analyzer tests
python -m mypy dna_analyzer
python -m coverage run -m unittest discover -s tests -v
python -m coverage combine
python -m coverage report
python -m pip_audit --local
```

When changing CLI behavior, update the README and include a test that runs the affected command. Use short synthetic sequences for test inputs.

Coverage includes subprocess CLI tests and fails below 75%. The dependency audit checks installed packages in the development environment and requires network access to the vulnerability database. The CLI has zero runtime dependencies.
