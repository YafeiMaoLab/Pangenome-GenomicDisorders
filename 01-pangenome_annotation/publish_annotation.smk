rule publish_annotation:
    input: list(map(str, EXPORT_INPUTS))
    output: list(RESULTS.files)
    params: keep=RESULTS.keep
    run:
        RESULTS.publish()

onsuccess:
    RESULTS.finish()
