$HOSTNAME = ""
params.outdir = 'results'  


if (!params.mask_gtf){params.mask_gtf = ""} 
if (!params.cellranger_count){params.cellranger_count = ""} 
if (!params.gtf){params.gtf = ""} 
if (!params.bam){params.bam = ""} 
if (!params.barcodes){params.barcodes = ""} 
if (!params.h5ad_file){params.h5ad_file = ""} 
// Stage empty file to be used as an optional input where required
ch_empty_file_1 = file("$baseDir/.emptyfiles/NO_FILE_1", hidden:true)
ch_empty_file_2 = file("$baseDir/.emptyfiles/NO_FILE_2", hidden:true)
ch_empty_file_3 = file("$baseDir/.emptyfiles/NO_FILE_3", hidden:true)

g_2_1_g_1 = params.mask_gtf && file(params.mask_gtf, type: 'any').exists() ? file(params.mask_gtf, type: 'any') : ch_empty_file_1
g_7_0_g_5 = params.cellranger_count && file(params.cellranger_count, type: 'any').exists() ? file(params.cellranger_count, type: 'any') : ch_empty_file_1
g_9_2_g_1 = file(params.gtf, type: 'any')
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
 path "output_files/*"  ,emit:g_5_outputDir00_g_1 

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

run_name = outs.toString().startsWith('NO_FILE')
    ? name
    : outs.toString().replaceFirst(/_outs$/, '')

"""
mkdir -p output_files

echo ${run_name}

if [[ ${outs} == NO_FILE* ]]; then
    # Create a folder using the task name so the structure matches the loop below
    mkdir -p output_files/${run_name}
    
    mv ${bam} output_files/${run_name}/input.bam
    mv ${bai} output_files/${run_name}/input.bam.bai
    mv ${barcodes} output_files/${run_name}/input_barcodes.tsv.gz


# --- SCENARIO B: Cell Ranger Output Directory ---
else
    # Check for Cell Ranger MULTI (Branching structure)
    if [ -d ${outs}/per_sample_outs ]; then
        echo "Detected Cell Ranger MULTI structure"
        
        # Loop through every directory inside per_sample_outs
        for sample_dir in ${outs}/per_sample_outs/*; do
            
            # Extract the sample name (e.g., "Sample_Alpha")
            s_name=\$(basename \$sample_dir)
            
            # Create a specific folder for this sample
            target_dir="output_files/\$s_name"
            mkdir -p "\$target_dir"
            
            # Move and Rename BAM
            # Note: In multi, it is named 'sample_alignments.bam'
            if [ -f "\$sample_dir/count/sample_alignments.bam" ]; then
                mv "\$sample_dir/count/sample_alignments.bam" "\$target_dir/input.bam"
                mv "\$sample_dir/count/sample_alignments.bam.bai" "\$target_dir/input.bam.bai"
                
                # Move Barcodes (Ensure we get the filtered matrix, not raw)
                mv "\$sample_dir/count/sample_filtered_feature_bc_matrix/barcodes.tsv.gz" "\$target_dir/input_barcodes.tsv.gz"
            else
                echo "Warning: No count data found for \$s_name in \$sample_dir"
                rm -rf "\$target_dir" # Clean up empty dir
            fi
        done

    # Check for Cell Ranger COUNT (Flat structure)
    elif [ -f ${outs}/possorted_genome_bam.bam ]; then
        echo "Detected Cell Ranger COUNT structure"
        
        # Use the run_name derived from the folder name
        mkdir -p output_files/${run_name}
        
        mv "${outs}/possorted_genome_bam.bam" output_files/${run_name}/input.bam
        mv "${outs}/possorted_genome_bam.bam.bai" output_files/${run_name}/input.bam.bai
        mv "${outs}/filtered_feature_bc_matrix/barcodes.tsv.gz" output_files/${run_name}/input_barcodes.tsv.gz

    else
        echo "ERROR: Unknown Cell Ranger structure in ${outs}"
        exit 1
    fi
fi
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
 tuple val(name), file(bam), file(barcodes)
 path mask_gtf
 path gtf_velo

output:
 path "${name}_output.loom"  ,emit:g_1_loom00_g_12 

container "quay.io/biocontainers/velocyto.py:0.17.17--py310h581d4b6_7"

when:
params.run_velocity == "yes"

script:
println name
println bam
println barcodes
mask_gtf_option = mask_gtf.name.startsWith('NO_FILE') ? "" : "-m ${mask_gtf}"

"""
mkdir -p velocyto_out
ls -lha
pwd
find .
cp ${bam} ./local_input.bam
echo "copy passed"
velocyto run -b ${barcodes} ${mask_gtf_option} -o velocyto_out local_input.bam ${gtf_velo}
echo "velocyto passed"
mv velocyto_out/*.loom ${name}_output.loom
echo "mv passed"
"""
}

//* autofill
if ($HOSTNAME == "default"){
    $CPU  = 8
    $MEMORY = 50
}
//* platform
//* platform
//* autofill

process process_anndata {

input:
 path loom_file
 path h5ad_file

output:
 path "processed_adata.h5ad"  ,emit:g_12_h5ad00_g_15 

container 'quay.io/viascientific/scvelo_shiny:1.1.4'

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

//* autofill
if ($HOSTNAME == "default"){
    $CPU  = 16
    $MEMORY = 64
}
//* platform
//* platform
//* autofill

process process_scVelo {

publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /scvelo_out.h5ad$/) "scVelo_out/$filename"}
input:
 path input_adata

output:
 path "scvelo_out.h5ad"  ,emit:g_15_h5ad00 

container "quay.io/viascientific/scvelo_shiny:1.1.4"

script:

// clusters = "seurat_clusters" //* @input @description:"Name of clusters column"
clusters = params.run_annotation == 'yes' ? 'sctype_classification' : 'seurat_clusters'

conditions = params.process_scVelo.conditions
k_steps = params.process_scVelo.k_steps
n_macrostates = params.process_scVelo.n_macrostates
target_clusters = params.process_scVelo.target_clusters

target_clusters_arg = (target_clusters == '') ? '' : "--target_clusters ${target_clusters}"

"""


precompute_analysis.py ${input_adata} \
    --group_col ${clusters} \
    --condition_col ${conditions} \
    --k_steps ${k_steps} \
    --n_macrostates ${n_macrostates} \
    ${target_clusters_arg} \
    --output_file scvelo_out.h5ad \
    --n_jobs 1

"""

}


workflow {

g_10_1_g_5= g_10_1_g_5.ifEmpty(ch_empty_file_2) 
g_11_2_g_5= g_11_2_g_5.ifEmpty(ch_empty_file_3) 


prepare_input_velocyto(g_7_0_g_5, ( params.bam ? g_10_1_g_5 : g_10_1_g_5.first() ) , ( params.barcodes ? g_11_2_g_5 : g_11_2_g_5.first() ) )
g_5_outputDir00_g_1 = prepare_input_velocyto.out.g_5_outputDir00_g_1.flatten().map { item -> return tuple( item.name, item / "input.bam", item / "input_barcodes.tsv.gz" ) }



velocyto(g_5_outputDir00_g_1,g_2_1_g_1,g_9_2_g_1)
g_1_loom00_g_12 = velocyto.out.g_1_loom00_g_12


process_anndata(g_1_loom00_g_12.collect(),g_13_1_g_12)
g_12_h5ad00_g_15 = process_anndata.out.g_12_h5ad00_g_15


process_scVelo(g_12_h5ad00_g_15)
g_15_h5ad00 = process_scVelo.out.g_15_h5ad00


}

workflow.onComplete {
println "##Pipeline execution summary##"
println "---------------------------"
println "##Completed at: $workflow.complete"
println "##Duration: ${workflow.duration}"
println "##Success: ${workflow.success ? 'OK' : 'failed' }"
println "##Exit status: ${workflow.exitStatus}"
}
