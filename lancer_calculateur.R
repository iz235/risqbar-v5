user_lib <- file.path(Sys.getenv("USERPROFILE"), "R", "win-library", "4.6")
.libPaths(c(user_lib, .libPaths()))
setwd("C:/Users/Zz/OneDrive - UPEC/Bureau/ITS3/Stage/risqbar_v5_R/calculateur")
shiny::runApp(".", port = 7891, launch.browser = TRUE)
