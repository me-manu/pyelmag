# Making a release

Uploads to PyPI and TestPyPI use [trusted publishing](https://docs.pypi.org/trusted-publishers/):
GitHub Actions proves its identity to PyPI, so no API token is stored anywhere.

## One-time setup

1. **PyPI**: log in at https://pypi.org, go to *Your account → Publishing → Add a new pending publisher* and enter
   - PyPI project name: `pyelmag`
   - Owner: `me-manu`
   - Repository name: `pyelmag`
   - Workflow name: `wheels.yml`
   - Environment name: `pypi`
2. **TestPyPI**: the same at https://test.pypi.org (separate account), with environment name `testpypi`.
3. **GitHub**: in the repository, *Settings → Environments*, create the environments `pypi` and `testpypi`.
   For `pypi`, add yourself as *required reviewer*, so every upload waits for your click.

## Every release

1. Set the version in `meson.build` (`project(..., version : ...)`), commit, push.
2. Optional dry run: *Actions → Wheels and release → Run workflow*, target `testpypi`.
   Then test it: `pip install -i https://test.pypi.org/simple/ --extra-index-url https://pypi.org/simple/ pyelmag`
3. Create a GitHub release with tag `vX.Y.Z`. Publishing the release builds the wheels and uploads them to PyPI.

A version number can be uploaded to PyPI only once, also after deleting it.
