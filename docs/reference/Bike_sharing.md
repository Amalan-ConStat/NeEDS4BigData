# Bike sharing data

Fanaee-T (2013) collected data to understand the bike sharing demands
under the rental and return process. The data in total contains 17,379
observations where we consider the covariates temperature, humidity and
windspeed to model the response, the number of bikes rented hourly.

## Usage

``` r
Bike_sharing
```

## Format

A data frame with 4 columns and 17,379 rows.

- `Rented_Bikes`:

  Number of bikes rented hourly

- `Temperature`:

  Hourly temperature

- `Humidity`:

  Hourly humidity

- `Windspeed`:

  Hourly windspeed

## Source

Extracted from

Fanaee-T H (2013) Bike Sharing. UCI Machine Learning Repository.

Available at: [doi:10.24432/C5W894](https://doi.org/10.24432/C5W894)

## Examples

``` r
nrow(Bike_sharing)
#> [1] 17379
```
