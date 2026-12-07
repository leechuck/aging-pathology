# Run from the extracted project root with R 4.5.0 and development libraries.
lib <- file.path(getwd(), 'code/vendor/Rlib')
dir.create(lib, recursive=TRUE, showWarnings=FALSE)
.libPaths(c(lib, .libPaths()))
x <- read.delim('code/reanalysis/environment/R-packages.lock.tsv', stringsAsFactors=FALSE, na.strings=NULL)
while(nrow(x)) {
  ready <- vapply(strsplit(x$dependencies, ',', fixed=TRUE), function(d) !any(d %in% x$package), logical(1))
  if(!any(ready)) stop('Dependency cycle in lock')
  for(i in which(ready)) {
    pkg <- x$package[i]; ver <- x$version[i]
    if(requireNamespace(pkg, quietly=TRUE) && as.character(packageVersion(pkg)) == ver) next
    cache <- 'code/reanalysis/environment/R-sources'
    dir.create(cache, recursive=TRUE, showWarnings=FALSE)
    dest <- file.path(cache, paste0(pkg, '_', ver, '.tar.gz'))
    if(!file.exists(dest)) {
      urls <- c(paste0('https://cran.r-project.org/src/contrib/Archive/',pkg,'/',basename(dest)),paste0('https://cran.r-project.org/src/contrib/',basename(dest)))
      ok <- FALSE
      for(url in urls) { status <- try(download.file(url,dest,mode='wb',quiet=TRUE),silent=TRUE); if(!inherits(status,'try-error') && status==0) {ok<-TRUE;break} }
      if(!ok) stop('Cannot fetch ',pkg)
    }
    install.packages(dest, repos=NULL, type='source', lib=lib)
    if(!requireNamespace(pkg, quietly=TRUE) || as.character(packageVersion(pkg)) != ver) stop('Version check failed: ',pkg)
  }
  x <- x[!ready,,drop=FALSE]
}
