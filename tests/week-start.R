library(rbms)

# January 1, 2023 was a Sunday.
sun <- ts_dwmy_table(2023, 2023, WeekDay1 = "sunday")
mon <- ts_dwmy_table(2023, 2023)
stopifnot(
  all(sun$WEEK_SINCE[1:7] == 1),
  sun$WEEK_SINCE[8] == 2,
  mon$WEEK_SINCE[1] == 1,
  all(mon$WEEK_SINCE[2:8] == 2),
  identical(sun$WEEK, mon$WEEK)
)
