rule set_kernel:
    input:
        f'{workflow.basedir}/envs/pythonGenomics.yaml'
    output:
        touch("results/.kernel.set")
    conda: f'{workflow.basedir}/envs/pythonGenomics.yaml'
    log:
        "logs/notebooks/set_kernel.log"
    shell: 
        """
        python -m ipykernel install --user --name=pythonGenomics 2> {log}
        """

rule genome_unzip:
    """
    Index the reference genome with samtools
    """
    input:
        config["reference"]["genome"],
    output:
        config["reference"]["genome"].rstrip(".gz"),
    log:
        "logs/GenomeUnzip.log",
    shell:
        "gzip -d -c {input} > {output} 2> {log}"


rule genome_index:
    """
    Index the reference genome with samtools
    """
    input:
        config["reference"]["genome"].rstrip(".gz"),
    output:
        config["reference"]["genome"].rstrip(".gz") + ".fai",
    log:
        "logs/GenomeIndex.log",
    wrapper:
        "v1.15.0/bio/samtools/faidx"


if config["pipeline"] == "parabricks":

    rule restrict_to_snps:
        """
        Filter out indels
        """
        input:
            "results/variantAnalysis/vcfs/haplotypecaller/variants.{contig}.vcf",
        output:
            temp("results/variantAnalysis/vcfs/variants.{contig}.vcf"),
        log:
            "logs/bcftoolsView/{contig}.log",
        conda:
            "../envs/variants.yaml"
        threads: 4
        shell:
            "bcftools view -v snps --threads {threads} -Ov -o {output} {input} 2> {log}"
