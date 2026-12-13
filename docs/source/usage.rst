Usage
=====

.. contents:: Contents
    :local:

All of our usage examples are included in ``ciceroscm/notebooks``.

Parallel results
----------------

The parallel wrapper returns a DataFrame with metadata followed by year
columns. When all timeseries within a worker have matching integer years and
``float64`` values, the year columns use numeric ``float64`` dtype instead of
the previous ``object`` dtype. Other timeseries retain the original mixed-type
format. Metadata, row ordering and year alignment are unchanged.
