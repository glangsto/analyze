#/bin/python
# Convert modified Julian Day to Year, Month Day Touple of three integers
#HISTORY
#26Jun02 GIL Initial version from matchEvent
#
import datetime

def mjd2YMD(mjd):
    """
    Converts a Modified Julian Date (MJD) to a year, month, and day tuple.
    """
    # MJD 0 corresponds to November 17, 1858, 00:00:00 UTC
    mjd_epoch = datetime.datetime(1858, 11, 17, 0, 0, 0)

    # Calculate the timedelta from the MJD epoch
    # We subtract 0.5 from MJD because MJD starts at midnight, while JD starts at noon.
    # However, since we are directly working with datetime objects and their difference in days,
    # we can simply add the MJD value as days to the epoch.
    target_date = mjd_epoch + datetime.timedelta(days=mjd)

    return target_date.year, target_date.month, target_date.day, \
        target_date.hour, target_date.minute, target_date.second

