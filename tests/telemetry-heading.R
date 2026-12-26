library(ctmm)

# One missing heading should have the same effect as a missing speed.
track <- data.frame(individual.local.identifier=rep(c("A","B"),each=4),
                    timestamp=as.POSIXct("2020-01-01",tz="UTC")+rep(1:4,2)*60,
                    location.long=seq(10,10.07,length.out=8),
                    location.lat=seq(45,45.07,length.out=8),
                    ground.speed=1:8,heading=rep(c(0,90,180,270),2))

for(mode in c("row","col"))
{
  for(missing in list(6,5:8))
  {
    x <- y <- track
    x$heading[missing] <- NA
    y$ground.speed[missing] <- NA
    actual <- as.telemetry(x,na.rm=mode)
    expected <- as.telemetry(y,na.rm=mode)
    stopifnot(nrow(actual$B)==4,
              isTRUE(all.equal(as.data.frame(actual$B),as.data.frame(expected$B))))
  }
}

# Neither column alone supplies a complete velocity.
track$ground.speed[1:4] <- NA
track$heading[5:8] <- NA
result <- as.telemetry(track)
stopifnot(nrow(result$A)==4,nrow(result$B)==4,
          !any(c("speed","heading","vx","vy") %in% names(result$B)))
