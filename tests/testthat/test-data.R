test_that("prepare_daily averages max and min, drops 29 February and counts days from 0", {
  d <- data.frame(date = as.Date("2020-02-27") + 0:3, tmax = c(8, 9, 7, 10), tmin = c(1, 2, 0, 3),
                  tmean = c(4, 5, 3, 6))
  out <- prepare_daily(d)
  expect_equal(out$date, as.Date(c("2020-02-27", "2020-02-28", "2020-03-01")))
  expect_equal(out$temp, c(4.5, 5.5, 6.5))
  expect_equal(out$t, 0:2)
  expect_equal(prepare_daily(d, "mean", drop_feb29 = FALSE)$temp, c(4, 5, 3, 6))
})

test_that("prepare_daily rejects gaps and missing values", {
  d <- data.frame(date = as.Date("2021-01-01") + c(0, 1, 3), tmax = 1:3, tmin = 1:3)
  expect_error(prepare_daily(d), "first gap follows 2021-01-02")
  d <- data.frame(date = as.Date("2021-01-01") + 0:2, tmax = c(1, NA, 3), tmin = 1:3)
  expect_error(prepare_daily(d), "missing on 1 day")
  expect_error(prepare_daily(d[, c("date", "tmax")]), "lacks tmin")
})

test_that("requests are split into chunks and weighted as Open-Meteo counts them", {
  ch <- era5_chunks(as.Date("1980-01-01"), as.Date("1991-06-30"), 5)
  expect_equal(ch$start, as.Date(c("1980-01-01", "1985-01-01", "1990-01-01")))
  expect_equal(ch$end, as.Date(c("1984-12-31", "1989-12-31", "1991-06-30")))
  expect_equal(api_call_weight(as.Date("2020-01-01"), as.Date("2020-01-10"), 3), 1)
  expect_equal(api_call_weight(as.Date("2020-01-01"), as.Date("2020-01-28"), 3), 2)
  expect_equal(api_call_weight(as.Date("2020-01-01"), as.Date("2020-01-14"), 15), 1.5)
})

mock_open_meteo <- function(req) {
  q <- httr2::url_parse(req$url)$query
  days <- seq(as.Date(q$start_date), as.Date(q$end_date), by = "day")
  n <- length(days)
  httr2::response_json(body = list(
    latitude = 51, longitude = 4.5, elevation = 14, timezone = q$timezone,
    daily = list(time = format(days), temperature_2m_max = rep(10, n),
                 temperature_2m_min = rep(2, n), temperature_2m_mean = rep(6, n))
  ))
}

test_that("fetch_era5_daily asks for ERA5 at the nearest cell and combines the chunks", {
  urls <- character()
  httr2::local_mocked_responses(function(req) {
    urls <<- c(urls, req$url)
    mock_open_meteo(req)
  })
  d <- fetch_era5_daily(50.9, 4.53, "2015-01-01", "2021-12-31", timezone = "Europe/Brussels",
                        max_calls_per_minute = Inf)
  expect_length(urls, 2)
  q <- httr2::url_parse(urls[1])$query
  expect_equal(q$models, "era5")
  expect_equal(q$cell_selection, "nearest")
  expect_equal(q$elevation, "nan")
  expect_equal(q$timezone, "Europe/Brussels")
  expect_equal(q$daily, "temperature_2m_max,temperature_2m_min,temperature_2m_mean")
  expect_equal(d$date, seq(as.Date("2015-01-01"), as.Date("2021-12-31"), by = "day"))
  expect_equal(unique(d$tmax), 10)
  expect_equal(attr(d, "latitude"), 51)
})

test_that("API errors show Open-Meteo's reason", {
  httr2::local_mocked_responses(function(req) {
    httr2::response_json(status_code = 400,
                         body = list(error = TRUE, reason = "start_date is out of allowed range"))
  })
  expect_error(fetch_era5_daily(50.9, 4.53, "1900-01-01", "1900-01-10", max_calls_per_minute = Inf),
               "out of allowed range")
})

test_that("a live request returns ERA5 values", {
  skip_on_cran()
  skip_if_not(identical(Sys.getenv("TEMPSV_LIVE_TESTS"), "true"), "set TEMPSV_LIVE_TESTS=true to run")
  d <- fetch_era5_daily(50.9, 4.53, "2020-01-01", "2020-01-03", timezone = "Europe/Brussels")
  expect_equal(nrow(d), 3)
  expect_true(all(d$tmin <= d$tmean & d$tmean <= d$tmax))
})
