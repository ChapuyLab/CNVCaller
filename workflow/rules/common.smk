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

if 'target_file' in config:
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
    tumour_bam_file =  []
    print("tumour_bam_file not provided hoping this is a imported experiment")

normal_bam_file = config["normal_bam_file"] if "normal_bam_file" in config else []

if 'germline' in config:
    germline_file = config["germline"]
    vcffilepath = config["vcffilepath"]
else:
    vcffilepath = ''
    germline_file=''
    print('Running without LOH and purity predictions')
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
if isinstance(tumour_bam_file, list ):
    tumour_prefix = pid
else:
    tumour_prefix = getoutputprefix(tumour_bam_file)
    

reference = config["reference"] if "reference" in config else False

if 'notfilterCI' in config:
    notfilterCI=config['notfilterCI']
else:
    notfilterCI=False
