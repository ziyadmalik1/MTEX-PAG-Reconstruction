# Examples

`synthetic/` is the unedited output of the workflow for an artificial map, except that
the MATLAB workspace file was left out because of its size. The true structure has 68
complete grains with a mean of 11.77 µm (twins counted as grains).

To create the same map and run the workflow yourself:

```matlab
startup_mtex
addpath tests
make_synthetic_ctf('baseline.ctf');   % then run PAG_Reconstruction.mlx and select it
```

Results from experimental maps are not included. They require the data owner's approval.
