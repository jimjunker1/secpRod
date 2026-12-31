# bookdown::render_book(input = 'ignore/supp-docs/index.Rmd',
#                       output_format = 'bookdown::html_book',
#                       config_file = 'ignore/supp-docs/_bookdown.yml',
#                       output_dir = 'ignore/supp-docs/bookdown')

## as of 202-12-30 This is the current structure used for the supplemental documents
bookdown::render_book(
  input = './ignore/supp-docs/index.Rmd',
  output_format = 'bookdown::gitbook',
  config_file = './ignore/supp-docs/_bookdown.yml',
  output_dir = './ignore/supp-docs/_book',
  clean = TRUE
  )

# this will remove the _main_files folder which is left over from bookdown
system('rm -r _main_files')
