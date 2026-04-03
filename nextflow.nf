$HOSTNAME = ""
params.outdir = 'results'  


if (!params.mask_gtf){params.mask_gtf = ""} 
if (!params.cellranger_count){params.cellranger_count = ""} 
if (!params.gtf_velo){params.gtf_velo = ""} 
if (!params.bam){params.bam = ""} 
if (!params.barcodes){params.barcodes = ""} 
if (!params.h5ad_file){params.h5ad_file = ""} 
// Stage empty file to be used as an optional input where required
ch_empty_file_1 = file("$baseDir/.emptyfiles/NO_FILE_1", hidden:true)
ch_empty_file_2 = file("$baseDir/.emptyfiles/NO_FILE_2", hidden:true)
ch_empty_file_3 = file("$baseDir/.emptyfiles/NO_FILE_3", hidden:true)

g_2_2_g_1 = params.mask_gtf && file(params.mask_gtf, type: 'any').exists() ? file(params.mask_gtf, type: 'any') : ch_empty_file_1
g_7_0_g_5 = params.cellranger_count && file(params.cellranger_count, type: 'any').exists() ? file(params.cellranger_count, type: 'any') : ch_empty_file_1
g_9_3_g_1 = file(params.gtf_velo, type: 'any')
if (params.bam){
   Channel.fromPath(params.bam, type: 'any').map{ file -> tuple(file.baseName, file) }.set{g_10_1_g_5}
} else {
	g_10_1_g_5 = Channel.empty()
}
if (params.barcodes){
   Channel.fromPath(params.barcodes, type: 'any').map{ file -> tuple(file.baseName, file) }.set{g_11_2_g_5}
} else {
	g_11_2_g_5 = Channel.empty()
}
g_13_1_g_12 = file(params.h5ad_file, type: 'any')


process prepare_input_velocyto {

input:
 path outs
 tuple val(name), file(bam), file(bai)
 tuple val(name), file(barcodes)

output:
 tuple val("${new_name}"), file("output_files/input.bam"), file("output_files/input.bam.bai")  ,emit:g_5_bamFile00_g_1 
 tuple val("${new_name}"), file("output_files/input_barcodes.tsv.gz")  ,emit:g_5_inputFileTsv11_g_1 

when:
params.run_velocity == "yes"

script:

try {
	myVariable = bam
} catch (MissingPropertyException e) {
	bam = ""
}

try {
	myVariable = bai
} catch (MissingPropertyException e) {
	bai = ""
}

try {
	myVariable = barcodes
} catch (MissingPropertyException e) {
	barcodes = ""
}

new_name = outs.toString().startsWith('NO_FILE')
    ? name
    : outs.toString().replaceFirst(/_outs$/, '')

"""
mkdir -p output_files

if [[ ${outs} == NO_FILE* ]]; then
    mv ${bam} output_files/input.bam
    mv ${bai} output_files/input.bam.bai
    mv ${barcodes} output_files/input_barcodes.tsv.gz

else
    mv ${outs}/possorted_genome_bam.bam output_files/input.bam
    mv ${outs}/possorted_genome_bam.bam.bai output_files/input.bam.bai
    mv ${outs}/filtered_feature_bc_matrix/barcodes.tsv.gz output_files/input_barcodes.tsv.gz
fi
echo ${new_name}

"""
}

//* autofill
if ($HOSTNAME == "default"){
    $CPU  = 16
    $MEMORY = 50
}
//* platform
//* platform
//* autofill

process velocyto {

publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /${name}_output.loom$/) "loom_file/$filename"}
input:
 tuple val(name), file(bam), file(bai)
 tuple val(name), file(barcodes)
 path mask_gtf
 path gtf_velo

output:
 path "${name}_output.loom"  ,emit:g_1_loom00_g_12 

container "quay.io/biocontainers/velocyto.py:0.17.17--py310h581d4b6_7"

when:
params.run_velocity == "yes"

script:

mask_gtf_option = mask_gtf.name.startsWith('NO_FILE') ? "" : "-m ${mask_gtf}"

"""
echo ${name}
mkdir -p velocyto_out

cp ${bam} ./local_input.bam
velocyto run -b ${barcodes} ${mask_gtf_option} -o velocyto_out local_input.bam ${gtf_velo}

mv velocyto_out/*.loom ${name}_output.loom

"""
}


process process_anndata {

publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /processed_adata.h5ad$/) "h5ad_out/$filename"}
input:
 path loom_file
 path h5ad_file

output:
 path "processed_adata.h5ad"  ,emit:g_12_h5ad00 

container 'quay.io/mustafapir/scvelo_shiny:1.0.2'

when:
params.run_velocity == "yes"

script:

"""

preprocess_anndata.py \
    --h5ad ${h5ad_file} \
    --loom ${loom_file} \
    --output 'processed_adata.h5ad'

"""
}


workflow {

g_10_1_g_5= g_10_1_g_5.ifEmpty(ch_empty_file_2) 
g_11_2_g_5= g_11_2_g_5.ifEmpty(ch_empty_file_3) 


prepare_input_velocyto(g_7_0_g_5, ( params.bam ? g_10_1_g_5 : g_10_1_g_5.first() ) , ( params.barcodes ? g_11_2_g_5 : g_11_2_g_5.first() ) )
g_5_bamFile00_g_1 = prepare_input_velocyto.out.g_5_bamFile00_g_1
g_5_inputFileTsv11_g_1 = prepare_input_velocyto.out.g_5_inputFileTsv11_g_1



velocyto(g_5_bamFile00_g_1,g_5_inputFileTsv11_g_1,g_2_2_g_1,g_9_3_g_1)
g_1_loom00_g_12 = velocyto.out.g_1_loom00_g_12


process_anndata(g_1_loom00_g_12.collect(),g_13_1_g_12)
g_12_h5ad00 = process_anndata.out.g_12_h5ad00


}

workflow.onComplete {
println "##Pipeline execution summary##"
println "---------------------------"
println "##Completed at: $workflow.complete"
println "##Duration: ${workflow.duration}"
println "##Success: ${workflow.success ? 'OK' : 'failed' }"
println "##Exit status: ${workflow.exitStatus}"
}
