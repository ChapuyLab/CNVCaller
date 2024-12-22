def getBatchDir(wildcards, ext):
    if "filterffpe" in wildcards.filteration:
        batch_dir = "batch_output.filterffpe"
    else:
        batch_dir = "batch_output.nofilter"
    if "cnn" == ext:
        return wrkdir / batch_dir / "reference.cnn"

    return wrkdir / batch_dir / (tumour_prefix + "." + ext)


rule FilterChromosomome:
    input:
        normal_output=[],  #wrkdir / 'batch_output' / (normal_prefix + ".cnn") if normal else [],
        cnr=lambda wc: getBatchDir(wc, "cnr"),
        cns=lambda wc: getBatchDir(wc, "cns"),
    output:
        normal_output=[],  #wrkdir / (normal + ".cnn") if normal else [],
        cnr=wrkdir / ("{tumour}.{filteration}.cnr"),
        cns=wrkdir / ("{tumour}_base.{filteration}.cns"),
    params:
        chromosomes=(
            [str(i) for i in range(1, 23)] + ["X", "Y", "M", "MT"]
            if "chromosomes" not in config
            else config["chromosomes"]
        ),
    resources:
        mem_mb=4000,
        runtime=60,
        nodes=1,
    log:
        wrkdir / "logs" / ("FilterChromsomes_" + "{tumour}.{filteration}.log"),
    run:
        def checkChromosome(chromosome):
            if chromosome.replace("chr") in params.chromosomes:
                return True
            else:
                return False


        def checkandWrite(file_in, file_out):
            print(file_in, file_out)
            with open(file_in) as in_handle, open(file_out, "w") as out_handle:
                flag = True
                for line in in_handle:
                    if flag:
                        out_handle.write(line)
                    else:
                        chrom = line.split("\t")
                        if checkChromosome(chrom):
                            out_handle.write(line)


        print(len(input.normal_output))
        if len(input.normal_output) != 0:
            checkandWrite(input.normal_output, output.normal_output)
        checkandWrite(input.cnr, output.cnr)
        checkandWrite(input.cns, output.cns)


rule filterGermline:
    input:
        tumor_vcf=config["vcffilepath"],
        germline=germline_file,
    output:
        germlineVcf=wrkdir / "germline" / "germline.vcf",
    params:
        DEBUG=False,
    resources:
        mem_mb=20000,
        runtime=72 * 60,
        nodes=1,
    run:
        import gzip

        germline_snv = set()
        DEBUG = params.DEBUG
        with gzip.open(input.germline, "rt") as handle:
            for line in handle:
                if "#" == line[0]:
                    continue
                else:
                    line = line.strip().split("\t")
                    germline_snv.add(line[0] + line[1] + line[3] + line[4])
                    if DEBUG:
                        print(line[0] + line[1] + line[3] + line[4])
                        DEBUG = False
        DEBUG = params.DEBUG
        with open(input.tumor_vcf, "r") as handle, open(
            output.germlineVcf, "w"
        ) as handle_out:
            for line in handle:
                if "#" == line[0]:
                    handle_out.write(line)
                else:
                    if "germline" in line:
                        checkentry = line.strip().split("\t")
                        checkentry = (
                            checkentry[0]
                            + checkentry[1]
                            + checkentry[3]
                            + checkentry[4]
                        )
                        if DEBUG:
                            print(checkentry)
                            DEBUG = False

                        if checkentry in germline_snv:
                            handle_out.write(line)
