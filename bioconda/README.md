# Publishing a new version

These are the steps to publish CSA-MEM on GitHub and in [Bioconda](https://bioconda.github.io). The recipe is in the folder [csa-mem](csa-mem). It installs only `csa-mem`, because the original slaMEM is already in Bioconda with the name `slamem`.

## 1. Publish the version on GitHub

1. Update the version in `src/csamem.c`, `CITATION.cff` and `CHANGELOG.md`.
2. Run `make clean && make && make test`.
3. Push the changes, and check that the tests also pass in the *Actions* tab of the repository.
4. Create the release. Its tag must be the version with a `v` before it:

   ```bash
   git tag v1.0.0
   git push origin v1.0.0
   ```

   Then, in the page of the repository, go to *Releases*, *Draft a new release*, choose this tag, and publish it. If the repository was connected to [Zenodo](https://zenodo.org) before this, the release also gets a DOI.

Bioconda identifies each version by the checksum of its archive, so do not change or delete a tag after using it.

## 2. Add the package to Bioconda (only for the first version)

1. Calculate the checksum of the release:

   ```bash
   curl -sL https://github.com/andre99salgado/CSA-MEM/archive/refs/tags/v1.0.0.tar.gz | sha256sum
   ```

   and write it in the field `sha256` of `csa-mem/meta.yaml`, instead of the zeros.

2. Create a fork of [bioconda-recipes](https://github.com/bioconda/bioconda-recipes) on GitHub, and add the recipe to a new branch:

   ```bash
   git clone --depth 1 https://github.com/YOUR_USERNAME/bioconda-recipes.git
   cd bioconda-recipes
   git checkout -b csa-mem
   cp -r /path/to/CSA-MEM/bioconda/csa-mem recipes/
   git add recipes/csa-mem
   git commit -m "Add csa-mem"
   git push -u origin csa-mem
   ```

3. Open a pull request to `bioconda/bioconda-recipes`. The package is built and tested automatically for Linux and macOS.
4. When all the tests are green, write this comment in the pull request, and wait for someone of the Bioconda team to review it:

   ```
   @BiocondaBot please add label
   ```

5. After it is accepted, the package can be installed in a few hours. Then, add the installation with conda to the main `README.md` (the text is already there, inside a comment).

## 3. Next versions

Only the first part is needed. Bioconda finds the new releases automatically, and opens the pull request that updates the package.

## Testing the recipe before publishing

This builds the package in the same way as Bioconda, inside a copy of [bioconda-recipes](https://github.com/bioconda/bioconda-recipes) that has the new recipe, and needs [conda](https://bioconda.github.io):

```bash
conda create -n bioconda -c conda-forge -c bioconda bioconda-utils
conda activate bioconda
bioconda-utils lint --packages csa-mem
bioconda-utils build --packages csa-mem --force
```
