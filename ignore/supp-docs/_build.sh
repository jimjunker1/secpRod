#!/bin/sh

set -ev

Rscript -e "bookdown::render_book(input = 'ignore/supp-docs/index.Rmd', output_format = bookdown::html_book, config_file = 'ignore/supp-docs/_bookdown.yml')"

