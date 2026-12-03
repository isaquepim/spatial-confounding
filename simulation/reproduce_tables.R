# Export the published numerical tables without refitting the simulation.
source("published_tables.R")
dir.create("output", showWarnings = FALSE)
for (name in names(published_tables)) {
  write.csv(published_tables[[name]], file.path("output", paste0(name, ".csv")),
            row.names = FALSE, na = "")
}
