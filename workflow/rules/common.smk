from pathlib import Path

normal = (
    config["normal_sample"]
    if "normal_sample" in config
    else True if "normal_bam_file" in config else False
)

tumour = config["tumour_sample"]
print(tumour)
if not isinstance(tumour, list):
    tumour = [tumour]
wrkdir = Path(config["workdir"])


logdir = Path(config["logdir"])

# metadata = config["metadata"]

samples = [normal] + tumour

genome = config["genome"]

if "target_file" in config:
    target_file = config["target_file"]
else:
    target_file = []
    print("Target file not provided, most likely starting from intermediate step")

pid = config["pid"]
print(pid)

rg_normal = config["rg_normal"] if "rg_normal" in config else ""
rg_tumour = config["rg_tumour"]

if "tumour_bam_file" in config:
    tumour_bam_file = config["tumour_bam_file"]
else:
    tumour_bam_file = []
    print("tumour_bam_file not provided hoping this is a imported experiment")

normal_bam_file = config["normal_bam_file"] if "normal_bam_file" in config else []

if "germline" in config:
    germline_file = config["germline"]
    vcffilepath = config["vcffilepath"]
else:
    vcffilepath = ""
    germline_file = ""
    print("Running without LOH and purity predictions")
mapping_file = config["map_file"]

if "bin_size" in config:
    bin_size = config["bin_size"]
    if bin_size == "":
        bin_size = False
else:
    bin_size = False


def getoutputprefix(bam_file):
    bam_file = bam_file.split("/")[-1].split(".")[0]
    return bam_file


# normal_prefix=getoutputprefix(normal_bam_file)
if isinstance(tumour_bam_file, list):
    tumour_prefix = pid
else:
    tumour_prefix = getoutputprefix(tumour_bam_file)


reference = config["reference"] if "reference" in config else False

if "notfilterCI" in config:
    notfilterCI = config["notfilterCI"]
else:
    notfilterCI = False
high_purity = "high_purity" in config

if "purity" in config:
    if float(config["purity"])>0.8:
        print("High Purity detected")
        high_purity=True



wgs_mode = "wgs_mode" in config
G1000 = []
if wgs_mode:
    print("Creating an antitarget file for fix command")
    os.system("touch " + str(wrkdir / "batch_output" / "antitargetcoverage.cnn"))
    if "G1000" not in config:
        print("Please provide a filtered list of mutations as provided by ASCAT")
    else:
        G1000 = config["G1000"]

if not wgs_mode and "seg_met" in config and config["seg_met"] == "pscbs":
    if "extra" not in config:
        config["extra"] = "-t 0.75"


if "ploidy" in config:
    ploidy = True
    max_ploidy = str(float(config["ploidy"]) + 0.5)
    min_ploidy = str(float(config["ploidy"]) - 0.5)
else:
    ploidy = False
