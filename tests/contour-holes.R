library(ctmm)

# At level 0.43, the band around radius 5 excludes the centre.
g <- seq(-8,8,by=0.25)
r <- outer(g,g,function(x,y) sqrt(x^2+y^2))
check <- function(z,expected)
{
  UD <- methods::new("UD",list(r=list(x=g,y=g),CDF=pmin(z,1),dr=c(0.25,0.25)),
                     info=list(identity="ring",projection="+proj=utm +zone=31 +datum=WGS84"))
  shape <- as.sf(UD,level.UD=0.43)
  points <- sf::st_as_sf(data.frame(x=c(0,2,5,8),y=0),coords=c("x","y"),crs=sf::st_crs(shape))
  stopifnot(sf::st_is_valid(shape),
            identical(lengths(sf::st_intersects(points,shape))>0,expected))
}

band <- abs(r-5)/5
check(band,c(FALSE,FALSE,TRUE,FALSE))
# An island in the hole is part of the region again.
check(pmin(band,r/3),c(TRUE,FALSE,TRUE,FALSE))

# The contour of a separate patch can fall between a ring and its hole.
g <- seq(-16,16,by=0.25)
band <- abs(outer(g,g,function(x,y) sqrt(x^2+y^2))-5)/5
patch <- outer(g,g,function(x,y) sqrt(x^2+(y-11)^2))/8
UD <- methods::new("UD",list(r=list(x=g,y=g),CDF=pmin(band,patch,1),dr=c(0.25,0.25)),
                   info=list(identity="patch",projection="+proj=utm +zone=31 +datum=WGS84"))
file <- tempfile(fileext=".gpkg")
writeVector(UD,file,filetype="GPKG",level.UD=0.43)
stopifnot(sf::st_is_valid(sf::st_read(file,quiet=TRUE)))
