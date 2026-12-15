Weight GA on the M = 1000 Stage-3 binary optimum (Fig. 2(c)), written 2026-09-11.
This folder sits one level below the repository root (it was code/stage_3_weight_tuning_M1000/
on the server), so the same ../ paths work. They need, relative to it:
  ../calculateSpatialCoherence_sparse.m
  ../lk_dde23_sparse.m
  ../stage_3_piga_sparse/data_piga/piga_sparse_M_1000_rng_701_n_cores32.mat
  ../freq_disorders/M_1000/freq_disorder_M_1000_num_rng_w_701_std_w_14.mat
Run from this folder:
  SMOKE=1 bash run_piga_sparse_weighted_M1000.sh      (2 generations, check RAM with top / free -g)
  nohup bash run_piga_sparse_weighted_M1000.sh > launcher.out 2>&1 &   (production, ~1-1.3 days)
  RESUME=1 NGEN=2000 bash run_piga_sparse_weighted_M1000.sh            (continue to 2000 generations)
Progress: grep -h Generation log/piga_weighted_M_1000_*.log | tail
Results:  data_piga_weighted_M1000/  (*_ckpt.mat overwritten every 50 generations, *_gen_<g>_best.mat small,
          *_final.mat at the end; copy the whole folder back)
