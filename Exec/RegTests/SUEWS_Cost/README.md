# Exchange cost

Use the [adapter instructions](../../../Source/LandSurfaceModel/SUEWS/adapter/README.md)
to install the library at `$prefix` and generate `target/kcl.yml` with `make example`.
Run the following commands from the ERF root.

```sh
case_dir=Exec/RegTests/SUEWS_Cost
site=Source/LandSurfaceModel/SUEWS/adapter/target/kcl.yml
make -C "$case_dir" SUEWS_ROOT="$prefix" cost
"$case_dir/cost" "$site"
make -C "$case_dir" SUEWS_ROOT="$prefix" cost_cuda
"$case_dir/cost_cuda" "$site"
```

Only the last two lines need a CUDA device and toolkit. Set `CUDA_HOME` if
the toolkit is outside `/usr/local/cuda`. Each batch comprises serial calls
to independent handles. The first five exchanges warm up the library. The
median of the next 31 excludes initialisation and forcing preparation.
`copy_pair_us` is a separate median of 101 synchronised transfers of contiguous
forcing and flux arrays after four warm-ups. It excludes packing, MPI and
device kernels. ERF's [CUDA path](../SUEWS/README.md#nvidia-gpu-execution)
uses its own staging records, so these times are only a transfer control.

On an AMD EPYC 9454 with an NVIDIA A100 80 GB PCIe, 1, 16, 64 and 256
columns took 85.9, 1,354, 5,276 and 21,777 μs per batch. The corresponding
payload transfer pairs took 13.0, 13.5, 14.5 and 20.8 μs. These are
measurements from a single installation. No wall-time threshold is imposed.

## Compare host dispatch

With the batch and worker extensions installed, run the following from
the ERF root on a host with at least four available CPU cores.

```sh
make -C "$case_dir" SUEWS_ROOT="$prefix" dispatch
"$case_dir/dispatch" "$site"
"$case_dir/dispatch" "$site" 4
```

The two paths have independent handles and alternate which one runs first.
Each advances 36 steps including a rain pulse. The test compares all 14
outputs bit for bit after each step. It reports the two median times in
microseconds and the median of the 31 paired scalar-to-batch ratios after
five warm-ups. The optional second argument sets the number of host
workers. It defaults to one. The scalar calls advance one column at a
time. The batch can advance independent columns concurrently. These
timings exclude device work, ERF dynamics and output.
