test_that("annotate(by = 'season') handles UTC-midnight crossings across longitudes", {
  skip_if_not_installed("suncalc")

  # Banff, Canada (~115.6 W, 51.7 N): sunset crosses 00:00 UTC in mid-January
  df_west <- data.frame(
    timestamp = as.POSIXct("2010-01-12 12:00:00", tz = "UTC") + (0:4) * 86400,
    location.long = -115.57 + c(0, 0.01, 0.02, 0.01, 0),
    location.lat = 51.74 + c(0, 0.01, 0, -0.01, 0.005),
    individual.local.identifier = "west"
  )
  tel_west <- annotate(as.telemetry(df_west))
  daylen_west <- (tel_west$season + 1) * 12

  expect_false(anyNA(tel_west$season))
  expect_true(all(daylen_west > 8.0 & daylen_west < 8.5))
  expect_true(all(diff(daylen_west) > 0))
  cols_west <- color(tel_west, by = "season")
  expect_length(cols_west, 5)
  expect_false(anyNA(cols_west))

  # Far-eastern longitude (~175 E, 50 N): solar noon near 00:30 UTC
  df_east <- data.frame(
    timestamp = as.POSIXct("2010-01-12 00:00:00", tz = "UTC") + (0:4) * 86400,
    location.long = 175 + c(0, 0.01, 0.02, 0.01, 0),
    location.lat = 50 + c(0, 0.01, 0, -0.01, 0.005),
    individual.local.identifier = "east"
  )
  tel_east <- annotate(as.telemetry(df_east), by = "season")
  daylen_east <- (tel_east$season + 1) * 12

  expect_false(anyNA(tel_east$season))
  expect_true(all(daylen_east > 8.2 & daylen_east < 8.8))
  expect_true(all(diff(daylen_east) > 0))
  expect_false(anyNA(color(tel_east, by = "season")))

  # International date line (+/-180) across multiple individuals
  df_idl <- data.frame(
    timestamp = as.POSIXct(c(
      "2010-06-21 12:00:00", "2010-06-22 12:00:00",
      "2010-06-21 12:00:00", "2010-06-22 12:00:00"
    ), tz = "UTC"),
    location.long = c(-180, -179.99, 179.99, 180),
    location.lat = c(0, 0.01, 0, 0.01),
    individual.local.identifier = c("idl_w", "idl_w", "idl_e", "idl_e")
  )
  tel_idl <- annotate(as.telemetry(df_idl))
  expect_false(anyNA(tel_idl[[1]]$season))
  expect_false(anyNA(tel_idl[[2]]$season))
  expect_true(all(abs(tel_idl[[1]]$season) < 0.05))
  expect_true(all(abs(tel_idl[[2]]$season) < 0.05))
})

test_that("annotate(by = 'season') handles polar day, polar night, and transitions", {
  skip_if_not_installed("suncalc")

  # Northern and southern polar day and polar night
  df_polar <- data.frame(
    timestamp = as.POSIXct(c(
      "2010-06-21 12:00:00",
      "2010-06-22 12:00:00",
      "2010-12-21 12:00:00",
      "2010-12-22 12:00:00"
    ), tz = "UTC"),
    location.long = c(15, 15.01, 15, 15.01),
    location.lat = c(78, -78, 78, -78),
    individual.local.identifier = "polar"
  )
  tel_polar <- annotate(as.telemetry(df_polar), by = "season")
  expect_equal(tel_polar$season, c(1, -1, -1, 1))
  cols_polar <- color(tel_polar, by = "season")
  expect_length(cols_polar, 4)
  expect_false(anyNA(cols_polar))

  # High-latitude transition into polar day where suncalc can drop one event per day
  df_trans <- data.frame(
    timestamp = as.POSIXct("2010-04-15 11:00:00", tz = "UTC") + (0:7) * 86400,
    location.long = 22 + seq(0, 0.07, by = 0.01),
    location.lat = 78 + c(0, 0.01, 0, -0.01, 0, 0.01, 0, -0.01),
    individual.local.identifier = "trans"
  )
  tel_trans <- annotate(as.telemetry(df_trans), by = "season")
  daylen_trans <- (tel_trans$season + 1) * 12
  expect_false(anyNA(tel_trans$season))
  expect_true(all(diff(daylen_trans) >= 0))
  expect_true(all(tel_trans$season >= -1 & tel_trans$season <= 1))
  expect_false(anyNA(color(tel_trans, by = "season")))
})
