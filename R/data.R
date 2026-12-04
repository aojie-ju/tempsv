#' Fetch daily ERA5 temperatures from Open-Meteo
#'
#' Downloads daily maximum, minimum and mean 2 m air temperature from the ERA5
#' reanalysis through the Open-Meteo historical weather API
#' (<https://open-meteo.com/en/docs/historical-weather-api>). No API key is
#' needed; the free API is for non-commercial use.
#'
#' Days are calendar days in `timezone`. The values are ERA5's own: the API is
#' asked for the nearest grid cell (`cell_selection = "nearest"`) and for no
#' elevation adjustment (`elevation = "nan"`).
#'
#' Open-Meteo counts a request for one location as one call per two weeks of
#' data, and the free API allows 600 calls a minute. Long periods are split into
#' chunks of `chunk_years` years and spaced so that at most
#' `max_calls_per_minute` calls are used per minute. A request refused with
#' HTTP 429 or 503 is retried after a minute.
#'
#' @param latitude,longitude Location in decimal degrees.
#' @param start_date,end_date First and last day, as `Date` or `"YYYY-MM-DD"`.
#' @param timezone Time zone that defines a day, such as `"Europe/Brussels"`.
#' @param chunk_years Length of each request in years.
#' @param max_calls_per_minute Open-Meteo calls to use per minute at most.
#' @param base_url API endpoint.
#' @return A data frame with columns `date`, `tmax`, `tmin` and `tmean`
#'   (degrees Celsius). Attributes `latitude`, `longitude` and `elevation`
#'   describe the grid cell the API used.
#' @source Hersbach, H. et al. (2023). ERA5 hourly data on single levels from
#'   1940 to present. ECMWF, Copernicus Climate Change Service.
#'   \doi{10.24381/cds.adbb2d47}. Served by Zippenfenig, P. (2023).
#'   Open-Meteo.com Weather API. \doi{10.5281/zenodo.7970649}. Licence:
#'   CC BY 4.0.
#' @export
#' @examples
#' \dontrun{
#' brussels <- fetch_era5_daily(50.90, 4.53, "1980-01-01", "2020-12-31",
#'                              timezone = "Europe/Brussels")
#' }
fetch_era5_daily <- function(latitude, longitude, start_date, end_date,
                             timezone = "GMT", chunk_years = 5,
                             max_calls_per_minute = 500,
                             base_url = "https://archive-api.open-meteo.com/v1/archive") {
  start_date <- as.Date(start_date)
  end_date <- as.Date(end_date)
  if (length(start_date) != 1 || length(end_date) != 1 ||
      is.na(start_date) || is.na(end_date) || end_date < start_date) {
    stop("`start_date` and `end_date` must be single dates with start_date <= end_date.",
         call. = FALSE)
  }
  vars <- c("temperature_2m_max", "temperature_2m_min", "temperature_2m_mean")
  chunks <- era5_chunks(start_date, end_date, chunk_years)
  pieces <- vector("list", nrow(chunks))
  cells <- vector("list", nrow(chunks))
  for (i in seq_len(nrow(chunks))) {
    wait_for_budget()
    req <- httr2::request(base_url)
    req <- httr2::req_url_query(
      req,
      latitude = latitude, longitude = longitude,
      start_date = format(chunks$start[i]), end_date = format(chunks$end[i]),
      daily = vars, timezone = timezone,
      models = "era5", cell_selection = "nearest", elevation = "nan",
      .multi = "comma"
    )
    req <- httr2::req_user_agent(req, "tempsv (R package)")
    req <- httr2::req_error(req, body = open_meteo_reason)
    req <- httr2::req_retry(
      req, max_tries = 3,
      is_transient = function(resp) httr2::resp_status(resp) %in% c(429, 503),
      backoff = function(attempt) 61
    )
    resp <- httr2::req_perform(req)
    spend_budget(api_call_weight(chunks$start[i], chunks$end[i], length(vars)),
                 max_calls_per_minute)
    body <- jsonlite::fromJSON(httr2::resp_body_string(resp), simplifyVector = TRUE)
    pieces[[i]] <- parse_open_meteo(body, vars)
    cells[[i]] <- c(latitude = body$latitude, longitude = body$longitude,
                    elevation = body$elevation)
  }
  out <- do.call(rbind, pieces)
  rownames(out) <- NULL
  if (length(unique(cells)) > 1) {
    warning("Open-Meteo used more than one grid cell across the chunks.", call. = FALSE)
  }
  attr(out, "latitude") <- cells[[1]][["latitude"]]
  attr(out, "longitude") <- cells[[1]][["longitude"]]
  attr(out, "elevation") <- cells[[1]][["elevation"]]
  out
}

# Consecutive periods of at most `chunk_years` years covering [start, end].
era5_chunks <- function(start, end, chunk_years) {
  starts <- seq(start, end, by = paste(chunk_years, "years"))
  data.frame(start = starts, end = c(starts[-1] - 1, end))
}

# Open-Meteo's weighting: more than 10 variables or more than 14 days count as
# a fraction of extra calls (https://open-meteo.com/en/pricing).
api_call_weight <- function(start, end, n_vars) {
  days <- as.numeric(end - start) + 1
  max(1, n_vars / 10) * max(1, days / 14)
}

budget <- new.env(parent = emptyenv())

wait_for_budget <- function() {
  if (is.null(budget$next_ok)) return(invisible())
  delay <- as.numeric(difftime(budget$next_ok, Sys.time(), units = "secs"))
  if (delay > 0) Sys.sleep(delay)
  invisible()
}

spend_budget <- function(weight, max_calls_per_minute) {
  budget$next_ok <- Sys.time() + 60 * weight / max_calls_per_minute
  invisible()
}

parse_open_meteo <- function(body, vars) {
  d <- body$daily
  missing <- setdiff(c("time", vars), names(d))
  if (length(missing) > 0) {
    stop("The Open-Meteo response lacks ", paste(missing, collapse = ", "), ".",
         call. = FALSE)
  }
  data.frame(
    date = as.Date(d$time),
    tmax = as.numeric(d[[vars[1]]]),
    tmin = as.numeric(d[[vars[2]]]),
    tmean = as.numeric(d[[vars[3]]])
  )
}

open_meteo_reason <- function(resp) {
  body <- tryCatch(jsonlite::fromJSON(httr2::resp_body_string(resp)),
                   error = function(e) NULL)
  if (is.list(body) && is.character(body$reason)) paste("Open-Meteo:", body$reason) else character()
}

#' Prepare a daily temperature series for estimation
#'
#' Builds the series the estimators use, following Alfonsi and Vadillo (2024):
#' the daily temperature is \eqn{(T_{max} + T_{min}) / 2}, 29 February is
#' removed so that every year has 365 days and the seasonal terms stay in
#' phase, and `t` counts days from 0.
#'
#' @param data Data frame with a `date` column and `tmax` and `tmin` (or
#'   `tmean`) in degrees Celsius, such as the result of [fetch_era5_daily()].
#'   Dates must be consecutive and temperatures complete.
#' @param temperature `"minmax"` for \eqn{(T_{max} + T_{min}) / 2}, the
#'   definition used by temperature derivative contracts and by the paper;
#'   `"mean"` for the mean of the hourly values (`tmean`).
#' @param drop_feb29 Remove 29 February.
#' @return Data frame with columns `date`, `temp` and `t`.
#' @export
#' @examples
#' d <- data.frame(date = as.Date("2020-02-27") + 0:3,
#'                 tmax = c(8, 9, 7, 10), tmin = c(1, 2, 0, 3))
#' prepare_daily(d)
prepare_daily <- function(data, temperature = c("minmax", "mean"), drop_feb29 = TRUE) {
  temperature <- match.arg(temperature)
  if (!is.data.frame(data) || !"date" %in% names(data)) {
    stop("`data` must be a data frame with a `date` column.", call. = FALSE)
  }
  needed <- if (temperature == "minmax") c("tmax", "tmin") else "tmean"
  missing <- setdiff(needed, names(data))
  if (length(missing) > 0) {
    stop("`data` lacks ", paste(missing, collapse = " and "),
         ", needed for temperature = \"", temperature, "\".", call. = FALSE)
  }
  date <- as.Date(data$date)
  ord <- order(date)
  date <- date[ord]
  temp <- if (temperature == "minmax") (data$tmax[ord] + data$tmin[ord]) / 2 else data$tmean[ord]
  if (anyNA(date) || anyDuplicated(date) > 0) {
    stop("`date` must have no missing values and no duplicates.", call. = FALSE)
  }
  gaps <- which(diff(date) != 1)
  if (length(gaps) > 0) {
    stop("Dates must be consecutive; the first gap follows ", format(date[gaps[1]]), ".",
         call. = FALSE)
  }
  if (anyNA(temp)) {
    stop("Temperature is missing on ", sum(is.na(temp)), " day(s), first on ",
         format(date[which(is.na(temp))[1]]), ".", call. = FALSE)
  }
  keep <- if (drop_feb29) format(date, "%m-%d") != "02-29" else rep(TRUE, length(date))
  out <- data.frame(date = date[keep], temp = temp[keep])
  out$t <- seq_len(nrow(out)) - 1
  out
}
