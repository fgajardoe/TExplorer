THREADS=3

# get parameters from config file
PREFIX=config["prefix"]
TXDB=config["Txdb"]
RMGR=config["TEannotation"]
TE_CLASS_EQ=config["TEclassification"]
FLANK=config["flankingRegionSize"]
DE_table=config["DEanalysisTable"]
REGIONS=config["FocusOnRegions"]
TE_ORIENTATION_AWARE_AT_JACCARD=config["TEorientationAwareForJaccardCalculation"]
TE_LEVEL=config["TElevel"]
TE_ORDERS=config["TEorders"]

GENE_TRANSCRIPT_EQ=config["GeneNameTranscriptEquivalence"]

# not a parameter. Do not change
TXS_LISTS_TO_CALCULATING_JACCARD=["UpRegulated", "DownRegulated"]

# flank must be a number
wildcard_constraints:
	flank="\d+"

CONTAINER_CMD="docker run -v `pwd`:/home/user -w /home/user/ fgajardoe/r-custom:latest "

rule all:
	input:
		PREFIX+".jaccardHistograms.pdf",
		PREFIX+".jaccardBoxplots.pdf"

rule makeTEtable:
        input:
                TXDB,
                RMGR
        params:
                "{whichRegions}", #transcripts" or "exons", or "introns", "upstream", "downstream"
                "{flank}" # any integer
        output:
                PREFIX+".TEtable.{whichRegions}-regions.flank-{flank}bp.RData"
        threads: THREADS
        shell: CONTAINER_CMD+" Rscript scr/buildTable.R {input} {params} {threads} {output}"
        #shell: "Rscript scr/buildTable.R {input} {params} {threads} {output}"

rule unifyTEtables:
	input:
		expand(PREFIX+".TEtable.{whichRegions}-regions.flank-{flank}bp.wJaccardFor{txsLstForJaccard}.RData",whichRegions=REGIONS,flank=FLANK,txsLstForJaccard=TXS_LISTS_TO_CALCULATING_JACCARD)
	params:
		PREFIX
	output:
		PREFIX+".UnifiedTEtable.RData"
	shell: CONTAINER_CMD+" Rscript scr/unifyTEtables.R {params} {input}"


rule produceListsForUpAndDownRegulatedGenes:
	input:
		DE_table
	output:
		up=PREFIX+".UpRegulated.lst",
		down=PREFIX+".DownRegulated.lst"
	shell:
		"cat {input} |grep -v logFC | awk '{{if($2>0){{ print $1 > \"{output.up}\"  }}else{{ print $1 > \"{output.down}\"  }}}}'"

rule getLongestIsoformTxIDfromGeneNamesLst:
	input:
		eq=GENE_TRANSCRIPT_EQ,
		up=PREFIX+".UpRegulated.lst",
		down=PREFIX+".DownRegulated.lst"
	output:
		upOut=PREFIX+".UpRegulated.mrnaId.lst",
		downOut=PREFIX+".DownRegulated.mrnaId.lst"
	shell:
		"""
		cat {input.up} | awk 'BEGIN{{while(getline < \"{input.eq}\"){{ mrnaid[$1]=$2  }} }}{{print mrnaid[$0]}}' > {output.upOut} && \
		cat {input.down} | awk 'BEGIN{{while(getline < \"{input.eq}\"){{ mrnaid[$1]=$2  }} }}{{print mrnaid[$0]}}' > {output.downOut}
		"""


rule getJaccardDEuniverse:
	input:
		up=PREFIX+".UpRegulated.mrnaId.lst",
		down=PREFIX+".DownRegulated.mrnaId.lst"
	output:
		PREFIX+".allDE.mrnaId.lst"
	shell:
		"cat {input} > {output}"

rule calcTEjaccardFromLst:
	input:
		rd=PREFIX+".TEtable.{whichRegions}-regions.flank-{flank}bp.RData",
        	lst=PREFIX+".{txsLstForJaccard}.mrnaId.lst",
		tx=TXDB,
		u=PREFIX+".allDE.mrnaId.lst"
	params:
		TEorientationAware=TE_ORIENTATION_AWARE_AT_JACCARD,
		summarizationLevel=TE_LEVEL,
		TEordersToKeep=TE_ORDERS,
		Label="{txsLstForJaccard}"
	output:
		PREFIX+".TEtable.{whichRegions}-regions.flank-{flank}bp.wJaccardFor{txsLstForJaccard}.RData"
	threads: THREADS
	shell: CONTAINER_CMD+" Rscript scr/calcJaccardIndex.v2.R {input.rd} {input.lst} {input.tx} {params} {input.u} {threads} {output}"

rule plotHistograms:
	input: PREFIX+".UnifiedTEtable.RData"
	params:
		PREFIX
	output: PREFIX+".jaccardHistograms.pdf"
	shell: CONTAINER_CMD+" Rscript scr/plotHistograms.R {params}"

rule plotBoxplots:
	input: PREFIX+".UnifiedTEtable.RData"
	params:
		PREFIX
	output: PREFIX+".jaccardBoxplots.pdf"
	shell: CONTAINER_CMD+" Rscript scr/plotBoxplots.R {params}"


# parece que esta regla no la use
rule compareJaccardDistributions:
	input:
		PREFIX+".TEjaccardIndex.downstream-regions.flank-{flank}bp.sense-insertions.RData",
		PREFIX+".TEjaccardIndex.downstream-regions.flank-{flank}bp.antisense-insertions.RData",
		PREFIX+".TEjaccardIndex.upstream-regions.flank-{flank}bp.sense-insertions.RData",
		PREFIX+".TEjaccardIndex.upstream-regions.flank-{flank}bp.antisense-insertions.RData"
	output:
		PREFIX+".compareUpstreamVsDownstreamJaccardIndexByTEfam.flank-{flank}bp.TEorder-boxplots.pdf",
		PREFIX+".compareUpstreamVsDownstreamJaccardIndexByTEfam.flank-{flank}bp.TEsuperfam-boxplots.pdf"
	shell:
		"Rscript scr/compareUpstreamVsDownstreamJaccardIndexByTEfam.R {input} {output}"
