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
        G1000 = G1000,
    output:
        germlineVcf=wrkdir / "germline" / "germline.vcf",
    params:
        wgs_mode=wgs_mode,
        DEBUG=False,
        rg_normal=rg_normal,
        rg_tumor=rg_tumour,
        high_purity = high_purity,
    resources:
        mem_mb=20000,
        runtime=72 * 60,
        nodes=1,
    run:
        import gzip
        from contextlib import nullcontext
        germline_snv = set()
        ignore=["blatReject", "clustered_events", "t_lod", "str_contraction", "read_position", "position", "fragment_length", "multiallelic", "clipping", "strand_artifact", "strand_bias", "slippage", "weak_evidence", "orientation", "haplotype"]
        if params.rg_normal:
            ignore.append("PASS")
        def smart_open(filename, mode='rt'):
            if filename.endswith('.gz'):
                return gzip.open(filename, mode)
            else:
                return open(filename, mode)
        G1000=set()
        if params.wgs_mode:
            with open(input.G1000) as handle:
                for line in handle:
                    G1000.add(line.strip().replace('\t', ':'))
        def checkG1000(entry, G1000):
            return ':'.join(entry.split(':')[:2]) in G1000

        def tumor_only(checkentry, germline_snv, tumor_index, G1000=set()):
            info=checkentry[tumor_index].split(':')
            Ref=int(info[1].split(',')[0])
            Alt=int(info[1].split(',')[1])
            DP=Ref+Alt
            AF=float(info[2])
            checkentry = ':'.join([checkentry[0], checkentry[1], checkentry[3], checkentry[4]])
            if not params.high_purity:
                return checkentry in germline_snv and DP > 10 and Alt > 3 and AF>0.15 and AF < 0.85 
            else:
                return checkentry in germline_snv and DP > 10 and Alt > 3 and AF>0.05 and AF < 0.95
            
            
        def tumor_normal(checkentry, tumor_index, normal_index, G1000=set()):
            info=checkentry[normal_index].split(':')
            Ref=int(info[1].split(',')[0])
            Alt=int(info[1].split(',')[1])
            AF=float(info[2])
            DP=Ref+Alt
            return len(checkentry[3])==1 and len(checkentry[4])==1 and DP >10 and Alt > 3 and AF>0.35 and AF < 0.65 

        rg_normal=params.rg_normal
        rg_tumor=params.rg_tumor

        if rg_normal=='':
            with smart_open(input.germline, "rt") as handle:
                if ".txt" in input.germline:
                    for line in handle:
                        germline_snv.add(line.strip())
                else:
                    for line in handle:
                        if '#'  in line:
                            continue
                        else:
                            line=line.strip().split('\t')
                            AF=line[-1].split('AF=')[-1].split(';')[0]
                            if ',' in AF:
                                continue
                            else:
                                AF=float(AF)
                            if AF>0.001:
                                germline_snv.add(":".join([line[0], line[1], line[3], line[4]]))
        # df=[]    
        with smart_open(input.tumor_vcf) as handle, open(output.germlineVcf, "w") as handle_out:
            for line in handle:
                trueGermline=False
                if "#" == line[0]:
                    if '#CHROM' in line:
                        # print(line, rg_tumor, rg_normal)
                        tumor_index=[i for i,val in enumerate(line.strip().split('\t'))  if val==rg_tumor][0]
                        if rg_normal:
                            normal_index=[i for i,val in enumerate(line.strip().split('\t'))  if val==rg_normal][0]
                    handle_out.write(line)
                else:
                    checkentry = line.strip().split("\t")
                    if any(i in checkentry[6] for i in ignore):
                        continue
                    if rg_normal == '':
                        trueGermline=tumor_only(checkentry, germline_snv, tumor_index)
                    else:
                        trueGermline=tumor_normal(checkentry, tumor_index, normal_index)
                    if params.wgs_mode:
                        if not checkG1000(':'.join([checkentry[0], checkentry[1]]), G1000):
                            trueGermline=False
                    if trueGermline:
                        handle_out.write(line)
                        # chrom, pos = checkentry[0], int(checkentry[1])
                        # info = checkentry[tumor_index].split(':')
                        # AF=float(info[2])
                        # if params.seg_met="pscbs":
                        #     handle_tab.write('\t'.join([str(chrom), str(pos), str(AF)])+'\n')
                        # info=checkentry[tumor_index].split(':')
                        # Ref=int(info[1].split(',')[0])
                        # Alt=int(info[1].split(',')[1])
                        # AF=float(info[2])
                        # df.append([checkentry[0], checkentry[1], checkentry[3], checkentry[4], Ref, Alt, AF])
                    