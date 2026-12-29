# Runtime notes

The Windows `.venv` directory is intentionally not committed because it
contains machine-specific executable paths.

The repository should retain its canonical dependency definitions, such as
requirements.txt, pyproject.toml, or environment.yml.

The dated requirements snapshot records the active Python environment at
recovery time. Validate it before treating it as the project's canonical lock.
