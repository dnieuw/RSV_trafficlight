library(data.table)
library(stringr)
library(Biostrings)
library(DECIPHER)
library(jsonlite)
library(emoji)

library(shiny)
library(bslibdash)

library(shinyWidgets)
library(shinycssloaders)
library(DT)

rsv_nirsevimab_resistance_table_path <- "resistance_study_data.json"

subtype_mapping <- c(
"PP109421.1 Human respiratory syncytial virus A isolate hRSV/A/England/397/2017, complete genome" = "RSV_A",
"OP975389.1 Human respiratory syncytial virus B isolate hRSV/B/Australia/VIC-RCH056/2019, complete genome" = "RSV_B"
)

# Shared helpers
source("R/resistance_reference_helpers.R")

#Source modules
source("R/modules/welcome_module.R")
source("R/modules/sequence_quality_module.R")
source("R/modules/traffic_light_module.R")
source("R/modules/additional_info_module.R")

options(shiny.maxRequestSize = 20 * 1024^2)
options(shiny.reactlog = TRUE)

# Add shinyvalidate to replace the fasta validation field.
# Add shinywidgets to have better modal windows
# Add shiny conductor to create "tour" like tutorial of the app.