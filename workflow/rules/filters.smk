def getBatchDir(wildcards, ext):
    
    batch_dir = "batch_output"
    if "cnn" == ext:
        return wrkdir / batch_dir / "reference.cnn"

    return wrkdir / batch_dir / (tumour_prefix + "." + ext)


rule FilterChromosomome:
    input:
        normal_output=[],  #wrkdir / 'batch_output' / (normal_prefix + ".cnn") if normal else [],
        cnr=wrkdir / "batch_output" / "{tumour}.cnr",
        cns=wrkdir / "{tumour}_uncalibrated.cns",
    output:
        normal_output=[],  #wrkdir / (normal + ".cnn") if normal else [],
        cnr=wrkdir / ("{tumour}.filterchrom.cnr"),
        cns=wrkdir / ("{tumour}.filterchrom.cns"),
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
        wrkdir / "logs" / ("FilterChromsomes_" + "{tumour}.log"),
    run:
        def checkChromosome(chromosome):
            # print (chromosome)
            if chromosome.replace("chr", '') in params.chromosomes:

                return True
            else:
                return False


        def checkandWrite(file_in, file_out):
            # print(file_in, file_out)
            with open(file_in) as in_handle, open(file_out, "w") as out_handle:
                flag = True
                for line in in_handle:
                    if flag:
                        out_handle.write(line)
                        flag=False
                    else:
                        chrom = line.split("\t")[0]
                        #print(chrom)
                        if checkChromosome(chrom):
                            out_handle.write(line)

                            # print(len(input.normal_output))


        if len(input.normal_output) != 0:
            checkandWrite(input.normal_output, output.normal_output)
        checkandWrite(input.cnr, output.cnr)
        checkandWrite(input.cns, output.cns)


rule filterGermline:
    input:
        tumor_vcf=vcffilepath,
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
        def smart_open(filename, mode='rt'):
            if filename.endswith('.gz'):
                return gzip.open(filename, mode)
            else:
                return open(filename, mode)
        with smart_open(input.germline, "rt") as handle:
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
        with smart_open(input.tumor_vcf) as handle, open(
            output.germlineVcf, "w"
        ) as handle_out:
            for line in handle:
                if "#" == line[0]:
                    handle_out.write(line)
                else:
                    trueGermline = False
                    checkentry = line.strip().split("\t")
                    checkentry = (
                        checkentry[0]
                        + checkentry[1]
                        + checkentry[3]
                        + checkentry[4]
                    )
                    if checkentry in germline_snv or trueGermline:
                        handle_out.write(line)
