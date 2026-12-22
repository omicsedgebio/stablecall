"""Experiment settings. Public inputs only: ONT open data (giab_2025.01), GIAB v4.2.1, UCSC hg38."""

ONT = "https://ont-open-data.s3.amazonaws.com/giab_2025.01/basecalling"
GIAB = "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release"
REF_URL = "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/{chrom}.fa.gz"
CLAIR3_MODEL_URL = "https://cdn.oxfordnanoportal.com/software/analysis/models/clair3/{model}.tar.gz"
CLAIR3_IMAGE = "hkubal/clair3:v1.2.0"  # v1.x: ONT publishes TensorFlow models; Clair3 v2 cannot load them

# Same raw signal, basecalled by ONT with Dorado hac and sup v5.0.0 models.
BASECALLS = {"hac": "r1041_e82_400bps_hac_v500", "sup": "r1041_e82_400bps_sup_v500"}

SAMPLES = {
    "HG001": {
        "flowcells": ["PAW79146", "PAW81754"],
        "truth": "NA12878_HG001/NISTv4.2.1/GRCh38/HG001_GRCh38_1_22_v4.2.1_benchmark",
        "bed": ".bed",
    },
    "HG002": {
        "flowcells": ["PAW70337", "PAW71238"],
        "truth": "AshkenazimTrio/HG002_NA24385_son/NISTv4.2.1/GRCh38/HG002_GRCh38_1_22_v4.2.1_benchmark",
        "bed": "_noinconsistent.bed",
    },
    "HG003": {
        "flowcells": ["PAY87794", "PAY87954"],
        "truth": "AshkenazimTrio/HG003_NA24149_father/NISTv4.2.1/GRCh38/HG003_GRCh38_1_22_v4.2.1_benchmark",
        "bed": "_noinconsistent.bed",
    },
    "HG004": {
        "flowcells": ["PAY87778", "PAY88428"],
        "truth": "AshkenazimTrio/HG004_NA24143_mother/NISTv4.2.1/GRCh38/HG004_GRCh38_1_22_v4.2.1_benchmark",
        "bed": "_noinconsistent.bed",
    },
    "HG005": {
        "flowcells": ["PAW87816", "PAW88001"],
        "truth": "ChineseTrio/HG005_NA24631_son/NISTv4.2.1/GRCh38/HG005_GRCh38_1_22_v4.2.1_benchmark",
        "bed": ".bed",
    },
    "HG006": {
        "flowcells": ["PAY77227", "PBA16846"],
        "truth": "ChineseTrio/HG006_NA24694_father/NISTv4.2.1/GRCh38/HG006_GRCh38_1_22_v4.2.1_benchmark",
        "bed": ".bed",
    },
    "HG007": {
        "flowcells": ["PAY12990", "PBA20413"],
        "truth": "ChineseTrio/HG007_NA24695_mother/NISTv4.2.1/GRCh38/HG007_GRCh38_1_22_v4.2.1_benchmark",
        "bed": ".bed",
    },
}

MIN_DEPTH = 10  # a site is comparable only where both runs have at least this depth

SCOPES = {
    # Pilot: one genome, 5 Mb. Checks the pipeline end to end and the flip rate.
    "pilot": {"samples": ["HG002"], "regions": ["chr20:30000001-35000000"]},
    # Full: all seven genomes, chr20 in four chunks (chr20 is the GIAB/PrecisionFDA convention).
    "full": {
        "samples": list(SAMPLES),
        "regions": [
            "chr20:1-16000000",
            "chr20:16000001-32000000",
            "chr20:32000001-48000000",
            "chr20:48000001-64444167",
        ],
    },
}
