# Builds the apps of run_app() as websites that run in the browser, with no server. It uses shinylive, i.e., R compiled
# to WebAssembly. Run by the pkgdown workflow, after installing recalc:
#   Rscript .github/build-app.R <output folder>

output <- commandArgs(trailingOnly = TRUE)[1]
stopifnot(!is.na(output))

titles <- c("t-test" = "recalc: independent t-test",
            "whole-vs-subgroups" = "recalc: whole sample versus subgroups")
stopifnot(setequal(names(titles), recalc::list_apps()))

# strait is installed from GitHub, where shinylive would look for a version for the browser and stop, because there is
# none. Without the record of where it came from, shinylive only warns.
library_copy <- file.path(tempdir(), "library")
dir.create(library_copy)
stopifnot(file.copy(system.file(package = "strait", mustWork = TRUE), library_copy, recursive = TRUE))
record <- file.path(library_copy, "strait", "Meta", "package.rds")
strait <- readRDS(record)
strait$DESCRIPTION <- strait$DESCRIPTION[!grepl("^(Remote|Github)", names(strait$DESCRIPTION))]
saveRDS(strait, record)
.libPaths(c(library_copy, .libPaths()))

# recalc and strait are not in the repository of packages for the browser, so shinylive warns that it cannot find them
for (app in names(titles)) {
  withCallingHandlers(
    shinylive::export(system.file("apps", app, package = "recalc", mustWork = TRUE), output, subdir = app,
                      template_params = list(title = titles[[app]])),
    warning = function(w) if (grepl("recalc|strait", conditionMessage(w))) invokeRestart("muffleWarning"))
}

# Packages without compiled code also work in the browser as they are installed here. Add them next to the others.
packages <- file.path(output, "shinylive", "webr", "packages")
metadata <- readRDS(file.path(packages, "metadata.rds"))
add_installed <- function(metadata, package) {
  if (nzchar(system.file("libs", package = package))) stop(package, " has compiled code")
  file <- paste0(package, "_", utils::packageVersion(package), ".tgz")
  unlink(file.path(packages, package), recursive = TRUE)
  dir.create(file.path(packages, package))
  target <- file.path(normalizePath(file.path(packages, package)), file)
  old <- setwd(dirname(system.file(package = package)))
  on.exit(setwd(old))
  utils::tar(target, package, compression = "gzip", tar = "internal")
  metadata[[package]]$path <- paste0("packages/", package, "/", file)
  metadata[[package]]$cached <- TRUE
  version <- as.character(utils::packageVersion(package))
  metadata[[package]]$assets <- list(list(filename = file, url = "", version = version))
  metadata
}

# The repository for the browser can have older versions than these packages need, e.g., of roundwork. R in the browser
# does not check this, and the app only fails once it uses something that is missing. Replace these too, and check what
# the replacements need in turn.
add <- c("recalc", "strait")
while (length(add) > 0) {
  package <- add[1]
  metadata <- add_installed(metadata, package)
  imports <- trimws(strsplit(utils::packageDescription(package)$Imports, ",")[[1]])
  for (needed in regmatches(imports, regexec("^(\\S+)\\s*\\(>=\\s*(\\S+)\\)$", imports))) {
    if (length(needed) == 0) next
    version <- metadata[[needed[2]]]$assets[[1]]$version
    if (is.null(version)) {
      # e.g., cli and rlang, which are part of shinylive itself
      message("Not checked, because it comes with shinylive: ", package, " needs ", needed[1])
      next
    }
    if (utils::compareVersion(version, needed[3]) < 0) add <- c(add, needed[2])
  }
  add <- unique(add[-1])
}
saveRDS(metadata, file.path(packages, "metadata.rds"))

absent <- names(metadata)[vapply(metadata, function(package) is.null(package$path), logical(1))]
if (length(absent) > 0) stop("Not available for the browser: ", paste(absent, collapse = ", "))
