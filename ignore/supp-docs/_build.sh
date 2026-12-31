#!/bin/sh

set -ev

Rscript -e "bookdown::render_book(input = 'ignore/supp-docs/index.Rmd', output_format = 'bookdown::gitbook', config_file = 'ignore/supp-docs/_bookdown.yml', clean = TRUE)"

