# SD similarity

[inter_seg.smk](inter_seg.smk) runs the six scripts under [scripts/](scripts/). The SD workflow resolves these paths relative to this directory.

The database file is inherited from `inputs.sd_kmer_db` in graph preparation. To override it, set `discovery.similarity.kmer_db_dir` in [sd.config.yaml](../../sd.config.yaml) to the directory containing [`inter_seg_kmer.pkl`](https://synplotter.sjtu.edu.cn/complex_regions/data/inter_seg_kmer.pkl). The database is separate from the scripts. Use the [SD environment](../../environment.yaml) for the Python dependencies, including `kmerhash`.

See [method.md](method.md) for the scoring method and the [SD instructions](../../README.md) for inputs and execution.
