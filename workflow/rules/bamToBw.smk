rule bamToBw:
    input:
        "pre-analysis/{sample}/STAR/Aligned.sortedByCoord.markdup.out.bam"      
    output:
        "pre-analysis/ucsc/" + config["ref"]["build"] + "/" + "{sample}.bw"
    params:
        main="--binSize 1 --normalizeUsing CPM --centerReads",
        blacklist= config["ref"]["blacklist"]
    threads: 4

    log:
        "pre-analysis/{sample}/logs/BigWig.log"

    conda:
        "../envs/ngsmo.yaml"

    shell:
        "bamCoverage {params.main} -bl {params.blacklist} -b {input} -o {output}  -p {threads}  > {log} "

rule make_hub:
    input:
        expand("pre-analysis/ucsc/" + config["ref"]["build"] + "/{sample}.bw", sample=samples)
    output:
        trackDb = "pre-analysis/ucsc/" + config["ref"]["build"] + "/" + "trackDb.txt",
        hub = "pre-analysis/ucsc/hub.txt",
        genomes = "pre-analysis/ucsc/genomes.txt"
    params:
        bwDir= "pre-analysis/ucsc/" + config["ref"]["build"],
        build = config["ref"]["build"],
        email = config["hub"]["email"]

    conda:
        "../envs/python.yaml"

    script:
        "../scripts/make_trackDB.py"