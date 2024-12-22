rule createTarget:
    input:
        target_file=target_file,
    output:
        targets = wrkdir / 'targets.bed',
    params:
        bin_size = "-a "+str(bin_size) if bin_size else ""
    conda:
        "../envs/cnvkit.yaml"
    resources:
        mem_mb=8000,
        runtime=60,
        nodes=1
    log:
        wrkdir / "logs" / "Target.log"
    shell:
        "cnvkit.py target {input.target_file} {params.bin_size} -o {output.targets}"


rule createAntiTarget:
    input:
        mapping_file = mapping_file,
        target_file=wrkdir / 'targets.bed',
    output:
        antitargets = wrkdir / 'antitargets.bed',
    conda:
        "../envs/cnvkit.yaml"
    resources:
        mem_mb=8000,
        runtime=60,
        nodes=1
    log:
        wrkdir / "logs" / "anitTarget.log"
    shell:
        "cnvkit.py antitarget {input.target_file} -g {input.mapping_file} -o {output.antitargets}"
        

rule createFaltReference:
    input:
        genome=genome,
        targets = wrkdir / 'targets.bed',
        antitargets = wrkdir / 'antitargets.bed',
    output:
        flatreference = wrkdir / 'FlatRefence.cnn'
    conda:
        "../envs/cnvkit.yaml"
    resources:
        mem_mb=8000,
        runtime=60,
        nodes=1
    log:
        wrkdir / "logs" / ("flatRef.log"),
    shell:
        "cnvkit.py reference -o {output.flatreference} -f {input.genome} -t {input.targets} -a {input.antitargets}"



