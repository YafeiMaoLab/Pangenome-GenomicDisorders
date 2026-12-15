"""Run the common preprocessing before bubble-specific input preparation."""
from shared_preprocessing import run_shared, shared_products

SHARED_BUBBLE_OUTPUTS = shared_products(CFG["shared_plan"])

rule shared_bubble_preprocess:
    input:
        sources=CFG["shared_dependencies"],
        adapter=str(SCRIPTS / "shared_preprocessing.py")
    output:
        SHARED_BUBBLE_OUTPUTS
    params:
        config=CFG["shared_preprocess_config"],
        workflow=CFG["shared_workflow"],
        root=CFG["shared_preprocess"]
    threads: workflow.cores
    log: OUT + "/logs/shared_preprocess.log"
    run:
        import os
        run_shared(params.config, params.workflow, params.root, "all", threads,
                   log[0], executable=shutil.which("snakemake") or "snakemake", env=os.environ.copy())
