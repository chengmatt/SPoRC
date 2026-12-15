# List the processes a dsem can link to

Helper function with one entry for each deviation process a dsem can
link.

## Usage

``` r
dsem_process_table()
```

## Value

List with one entry per process, giving the `label` its series names
start with, the parameter array (`par`), the operating model array a
drawn series is written into (`sim_par`), every dimension of the
parameter array in order (`dim_names`, where `"Yr"` marks the year), the
sigma its own penalty uses (`sigma_par`), and whether that penalty reads
the map mirror of the array (`penalty_reads_map`), which is how the dsem
turns it off.
