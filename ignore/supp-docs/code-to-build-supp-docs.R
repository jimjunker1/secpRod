bookdown::render_book(input = 'ignore/supp-docs/index.Rmd',
                      output_format = 'bookdown::html_book',
                      config_file = 'ignore/supp-docs/_bookdown.yml',
                      output_dir = 'ignore/supp-docs/bookdown')

bookdown::render_book(
  input = 'ignore/supp-docs/index.Rmd',
  output_format = 'bookdown::gitbook',
  config_file = 'ignore/supp-docs/_bookdown.yml'
)


bookdown
