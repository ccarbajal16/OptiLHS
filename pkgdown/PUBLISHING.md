# Review and publish the OptiLHS documentation

The pkgdown configuration, website assets, and web-only article are excluded
from the R source tarball. Updating documentation here does not change the
package version or the CRAN submission.

## Build or preview locally

From the repository root, with the package dependencies and Pandoc installed:

```r
install.packages("pkgdown")
pkgdown::build_site(preview = FALSE)
```

Open `docs/index.html` in a browser. The example on the Quick start page
runs on synthetic data, so no personal or field datasets are needed.
To share a static review copy, archive the entire `docs/` folder.

## Publish after approval

For this public GitHub repository, configure GitHub Pages with a publishing
branch, or install the standard pkgdown GitHub Actions workflow with
`usethis::use_pkgdown_github_pages()` and review the resulting changes before
committing them. The expected public website URL is
`https://ccarbajal16.github.io/OptiLHS/`. Check the homepage, example and
reference pages live before adding that URL to the repository's About card.
Do not change the submitted CRAN archive simply to add a site URL.
