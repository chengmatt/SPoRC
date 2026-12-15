# Find the package's Rd database

Reads the help pages of the installed package. When these cannot be read
(e.g., under
[`pkgload::load_all`](https://pkgload.r-lib.org/reference/load_all.html)),
the package source folder is used instead, searching up to five folders
above the working directory.

## Usage

``` r
rd_database()
```

## Value

A named list of parsed Rd pages, empty when none can be found.
