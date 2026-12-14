# Local environment check. This step performs no package installation.
libs <- c("lcmm","marqLevAlg","mice","survival","splines")
versions <- vapply(libs,function(x){
 if(!requireNamespace(x,quietly=TRUE))stop("Install R package ",x)
 as.character(packageVersion(x))
},character(1))
stopifnot(versions["mice"]=="3.15.0",capabilities("png"))
if(versions["lcmm"]!="2.2.2")warning("The reference fit used lcmm 2.2.2.")
result <- data.frame(component=c("R",libs),version=c(as.character(getRversion()),versions))
write.csv(result,file.path(Sys.getenv("HCC_REBUILD_WORK"),"software_versions.csv"),row.names=FALSE)
print(result,row.names=FALSE)
