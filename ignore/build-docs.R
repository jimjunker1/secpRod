here::i_am("ignore/build-docs.R")
## knit the documents
### Full entry for supplemental
rmarkdown::render(
  input = here::here("ignore/supp-docs/Supplemental-full.Rmd"),
  output_format = 'pdf_document',
  output_dir = here::here("ignore/supp-docs"),
  output_file = "Supplemental-full",
  clean = TRUE
)


### Individual documents

rmarkdown::render(
  input = here::here("vignettes/simple-example.Rmd"),
  output_format = 'pdf_document',
  output_dir = here::here("ignore/supp-docs"),
  output_file = "01_simple-example",
  clean = TRUE
)

rmarkdown::render(
  input = here::here("vignettes/full-example.Rmd"),
  output_format = 'pdf_document',
  output_dir = here::here("ignore/supp-docs"),
  output_file = "02_full-example",
  clean = TRUE
)

rmarkdown::render(
  input = here::here("vignettes/articles/sampling-simulation.Rmd"),
  output_format = 'pdf_document',
  output_dir = here::here("ignore/supp-docs"),
  output_file = "03_sampling-simulation",
  clean = TRUE
)
