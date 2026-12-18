def helpMessage() {
    log.info nfcoreHeader()
    log.info"""

    Usage:

    nextflow run gongyh/nf-core-scgs --reads '*_R{1,2}.fastq.gz' -profile docker

    Input options:
    --reads <glob>                Input reads glob (default: data/*{1,2}.fastq.gz)
    --readPaths <list>            Structured sample/read list supplied in a Nextflow config
    --assemblies <csv>            Existing bulk assemblies (sample,assembly columns)
    --single_end                  Treat input reads as single-end
    --mode <bulk|sc|mc>           Select pure-culture bulk, single-cell (default), or multi-cell mini-meta
                                    mc requires at least one available binning method

    Reference options:
    --genome <name>               Configured iGenomes reference name
    --genomes <map>               Configured iGenomes reference map (normally set in a config)
    --fasta <path>                Reference genome FASTA
    --gff <path>                  Reference genome GFF annotation
    --vcf <path>                  VCF used with --fasta to construct a variation graph in sc mode
    --euk                         Analyse a eukaryotic genome
    --fungus                      Analyse a fungal genome
    --genus <name>                Supply genus context to CheckM

    Read processing and assembly:
    --notrim                      Skip adapter and quality trimming
    --saveTrimmed                 Publish trimmed reads
    --clip_r1 <int>               Remove bases from the 5' end of read 1
    --clip_r2 <int>               Remove bases from the 5' end of read 2
    --three_prime_clip_r1 <int>   Remove bases from the 3' end of read 1 after trimming
    --three_prime_clip_r2 <int>   Remove bases from the 3' end of read 2 after trimming
    --bbmap                       Remove host-derived reads with BBMap
    --host_ref <path>             Host reference sequence used with --bbmap
    --ass [true|false]            Assemble reads with SPAdes (default: true)
    --bulk_ass_mode <isolate|careful|meta>  SPAdes strategy in bulk mode (default: careful; meta requires paired-end reads)
    --fcs_adaptor_mode <prok|euk> Override FCS-adaptor mode (inferred from --euk or --fungus)
    --fcs_adaptor_min_length <int> Minimum contig length after cleaning, in bp (default: 1000)
    --mdmcleaner                  Remove contigs flagged by MDMcleaner from prokaryotic SAG assemblies
    --mdmcleaner_db <path>        MDMcleaner reference database base directory
    --sag_auto_decontam           Classify each SAG with Whokaryote and Tiara in sc mode
    --fcs_gx                      Clean bulk assemblies or classified eukaryotic SAGs with FCS-GX
    --fcs_gx_db <path>             FCS-GX database directory containing all.gxi
    --fcs_gx_taxids <path>         TSV with sample and taxid columns for assemblies screened by FCS-GX
    --no_normalize                Skip read normalization before assembly
    --pasa                        PASA scaffolding option for sc mode
    --refs_fna <path>             Enable PASA in sc mode with reference FASTAs or a PanTA database
    --allow_multi_align           Retain secondary and unmapped remapping alignments
    --saveAlignedIntermediates    Publish intermediate alignment BAM files
    --saturation                  Run sequencing saturation analysis

    Variant and genome analyses:
    --snv                         Call single-nucleotide variants with MonoVar in sc mode
    --cnv                         Call copy-number variants in sc mode
    --doubletd                    Detect doublets after MonoVar calling in sc mode
    --genomad                     Run geNomad analysis
    --checkm2                     Run CheckM2 when --checkm2_db is available
    --DNABERTS_dir <path>         Enable per-sample DCVBin in mc mode using sequence features
    --metabuli_db <path>          Enable per-sample TaxVAMB in mc mode using sequence and taxonomy
    --quickbin                    Enable per-sample QuickBin in mc mode using flat mode
    --split_bac_level <level>     TaxBin prokaryotic taxonomic level in mc mode (default: genus)
    --split_euk_level <level>     TaxBin eukaryotic taxonomic level in mc mode (default: genus)
    --graphbin                    Refine BlobTools assignments on de novo assemblies in sc mode
    --gtdbtk                      Run GTDB-Tk when --gtdb is available
    --pangenome                   Enable pangenome analysis
    --mgpg_db <path>              Microbiome graph pangenome database
    --genusName <name>            Genus name for pangenome analysis
    --coreGenesFile <path>        Core-genes list for pangenome analysis
    --completeness                Calculate pangenome completeness
    --tree                        Build a pangenome phylogenetic tree

    Annotation and ARG analyses:
    --kraken                      Run Kraken2 when --kraken2_db is available
    --blastn                      Run BLAST annotation when --nt_db is available
    --blob                        Run BlobTools when --blob_db is available
    --acdc                        Run ACDC in sc mode when --kraken1_db is available
    --eggnog                      Run EggNOG annotation when --eggnog_db is available
    --kofam                       Run KOfam annotation when profile and KO-list files are available
    --acquired                    Call acquired antimicrobial-resistance genes
    --point                       Call resistance-associated point mutations
    --pointfinder_species <name>  PointFinder species (default: escherichia_coli)
    --evalue <number>             E-value threshold for nt and UniProt searches (default: 1e-25)
    --blockSize <number>          DIAMOND sequence block size in billions of letters (default: 2.0)

    Databases and annotation resources:
    --genomad_db <path>           geNomad database
    --checkm2_db <path>           CheckM2 database
    --nt_db <path>                Directory containing NCBI nt or core_nt (nt takes priority)
    --blob_db <path>              BlobTools nodesDB.txt
    --krona_db <path>             Krona taxonomy.tab for offline use
    --uniprot_db <path>           UniProt proteomes database
    --uniprot_taxids <path>       UniProt sequence-to-taxonomy mapping
    --kraken2_db <path>           Kraken2 database
    --kraken1_db <path>           Kraken1 database for ACDC
    --eggnog_db <path>            EggNOG database
    --kofam_profile <path>        KOfam profile database
    --kofam_kolist <path>         KOfam KO-list file
    Prokaryotic genome annotation prioritizes PGAP, then Bakta, then Prokka.
    --pgap_dir <path>             Installed NCBI PGAP release with TaxCheck data
    --pgap_organism <name>        NCBI genus or species name for PGAP
    --pgap_organisms <tsv>        Per-bin PGAP organism names (id and organism columns)
    --prokka_proteins <path>      Trusted protein FASTA for Prokka or Bakta
    --bakta_db <path>             Bakta database directory
    --eukcc_db <path>             EukCC database for eukaryotic bin quality estimates
    --gtdb <path>                 GTDB database
    --bulk_abundance <path>       Optional Sylph bulk relative-abundance TSV (requires mc mode and GTDB-Tk)
    --bulk_top_n <int>            Maximum rank for bulk dominance (default: 10)
    --bulk_min_abundance_pct <number>  Minimum relative abundance percentage for dominance (default: 1.0)
    --helixer_modle_file <path>   Helixer model file for highest-priority eukaryotic prediction
    --metaeuk_db <path>           MetaEuk protein FASTA or MMseqs2 database for eukaryotic prediction
    --augustus_species <name>     Augustus species (default: saccharomyces)

    Output and execution:
    --outdir <path>               Output directory (default: ./results)
    --multiqc_config <path>       Custom MultiQC configuration file
    --email <address>             Address for the completion email
    --maxMultiqcEmailFileSize     Maximum MultiQC email attachment size in bytes (default: 25 MB)
    --monochrome_logs             Disable coloured log output
    --help                        Display this help message
    --awsqueue <name>             AWS Batch job queue
    --awsregion <region>          AWS Batch region
    -profile                      Configuration profile(s), for example: docker, singularity, conda
    """.stripIndent()
}

def display_header(summary, custom_runName, single_end, mode, read_pattern) {
    // Header log info
    log.info nfcoreHeader()
    //def summary = [:]
    summary['Run Name']         = custom_runName ?: workflow.runName
    if (!params.assemblies) {
        summary['Reads']        = read_pattern
        summary['Fasta Ref']    = params.fasta
        summary['Data Type']    = single_end ? 'Single-End' : 'Paired-End'
        summary['Trimming Step'] = BooleanParams.value(params, 'notrim') ? 'Skipped' : 'Trim Galore'
    }
    summary['Mode']             = mode
    if (params.bulk_abundance) {
        summary['Bulk profile'] = params.bulk_abundance
        summary['Bulk thresholds'] = "Top ${params.bulk_top_n}; minimum ${params.bulk_min_abundance_pct}%"
    }
    if(workflow.containerEngine) summary['Container'] = "$workflow.containerEngine - $workflow.container"
    summary['Output dir']       = params.outdir
    summary['Launch dir']       = workflow.launchDir
    summary['Working dir']      = workflow.workDir
    summary['Script dir']       = workflow.projectDir
    summary['User']             = workflow.userName
    if(workflow.profile == 'awsbatch'){
        summary['AWS Region']    = params.awsregion
        summary['AWS Queue']     = params.awsqueue
    }
    summary['Config Profile'] = workflow.profile
    if(params.config_profile_description) summary['Config Description'] = params.config_profile_description
    if(params.config_profile_contact)     summary['Config Contact']     = params.config_profile_contact
    if(params.config_profile_url)         summary['Config URL']         = params.config_profile_url
    if(params.email) {
        summary['E-mail Address']  = params.email
        summary['MultiQC maxsize'] = params.maxMultiqcEmailFileSize
    }
    log.info summary.collect { k,v -> "${k.padRight(18)}: $v" }.join("\n")
    log.info "\033[2m----------------------------------------------------\033[0m"
}

def create_workflow_summary(summary) {
    def yaml_file = workDir.resolve('workflow_summary_mqc.yaml')
    yaml_file.text  = """
    id: 'nf-core-scgs-summary'
    description: " - this information is collected when the pipeline is started."
    section_name: 'gongyh/nf-core-scgs Workflow Summary'
    section_href: 'https://github.com/gongyh/nf-core-scgs'
    plot_type: 'html'
    data: |
        <dl class=\"dl-horizontal\">
${summary.collect { k,v -> "            <dt>$k</dt><dd><samp>${v != null ? v : '<span style=\"color:#999999;\">N/A</a>'}</samp></dd>" }.join("\n")}
        </dl>
    """.stripIndent()

    return yaml_file
}

// Import modules from nf-core
include { FASTQC                } from '../modules/nf-core/fastqc/main'
include { BOWTIE2_BUILD         } from '../modules/nf-core/bowtie2/build/main'
// include { BOWTIE2_ALIGN         } from '../modules/nf-core/bowtie2/align/main'
include { BOWTIE2_ALIGN         } from '../modules/local/bowtie2_align'
include { MINIMAP2_ALIGN        } from '../modules/nf-core/minimap2/align/main'
include { QUALIMAP_BAMQC        } from '../modules/nf-core/qualimap/bamqc/main'
include { MULTIQC               } from '../modules/nf-core/multiqc/main'

// Import modules from local
include { GENOMAD_ENDTOEND      } from '../modules/local/genomad_endtoend'
include { SAVE_REFERENCE        } from '../modules/local/save_reference'
include { TRIMGALORE            } from '../modules/local/trimgalore'
include { KTUPDATETAXONOMY      } from '../modules/local/ktupdatetaxonomy'
include { KRAKEN                } from '../modules/local/kraken'
include { UMAP                  } from '../modules/local/scanpy/umap'
include { SATURATION            } from '../modules/local/saturation'
include { SAMTOOLS              } from '../modules/local/samtools'
include { PRESEQ                } from '../modules/local/preseq'
include { GTDBTK                } from '../modules/local/gtdbtk'
include { BULK_SPECIES_DOMINANCE } from '../modules/local/bulk_species_dominance'
include { BBMAP_ALIGN           } from '../modules/local/bbmap_align'
include { INDELREALIGN          } from '../modules/local/indelrealign'
include { MONOVAR               } from '../modules/local/monovar'
include { DOUBLETD              } from '../modules/local/doubletd'
include { ANEUFINDER            } from '../modules/local/aneufinder'
include { CIRCLIZE              } from '../modules/local/circlize'
include { NORMALIZE             } from '../modules/local/normalize'
include { BBNORM                } from '../modules/local/bbnorm'
include { SPADES                } from '../modules/local/spades'
include { PANTA; PASA           } from '../modules/local/pasa'
include { FCS_FCSADAPTOR; FCS_FCSADAPTOR as FCS_FCSADAPTOR_PASA } from '../modules/local/fcs_fcsadaptor'
include { MDMCLEANER            } from '../modules/local/mdmcleaner'
include { FCSGX                 } from '../modules/local/fcsgx'
include { SAG_DECONTAMINATION   } from '../subworkflows/local/sag_decontamination'
include { COMPLETENESS          } from '../modules/local/pangenome/completeness'
include { TREE                  } from '../modules/local/pangenome/tree'

include { QUAST_REF; QUAST_REF as QUAST_REF0          } from '../modules/local/quast_ref'
include { QUAST_DENOVO; QUAST_DENOVO as QUAST_DENOVO0 } from '../modules/local/quast_denovo'

include { BOWTIE2_REMAP         } from '../modules/local/bowtie2_remap'
include { REMAP                 } from '../modules/local/remap'
include { CHECKM_LINEAGEWF      } from '../modules/local/checkm_lineagewf'
include { CHECKM2               } from '../modules/local/checkm2'
include { BLASTN                } from '../modules/local/blastn'
include { DIAMOND_BLASTX        } from '../modules/local/diamond_blastx'
include { BLOBTOOLS             } from '../modules/local/blobtools'
include { REBLOBTOOLS           } from '../modules/local/reblobtools'
include { ACDC                  } from '../modules/local/acdc'
include { TSNE                  } from '../modules/local/tsne'
include { PROKKA                } from '../modules/local/prokka'
include { ANNOTATE_PROKARYOTIC_GENOMES } from '../subworkflows/local/annotate_prokaryotic_genomes'
include { UNIOP                 } from '../modules/local/uniop'
include { PROMPREDICT           } from '../modules/local/prompredict'
include { PHISPY                } from '../modules/local/phispy'
include { AUGUSTUS              } from '../modules/local/augustus'
include { METAEUK               } from '../modules/local/metaeuk'
include { HELIXER               } from '../modules/local/helixer'
include { EUKCC                 } from '../modules/local/eukcc'
include { EGGNOG                } from '../modules/local/eggnog'
include { KOFAMSCAN; KOFAMSCAN as KOFAMSCAN_FOR_SPLIT } from '../modules/local/kofamscan'
include { STARAMR               } from '../modules/local/staramr'
include { GRAPHBIN              } from '../modules/local/graphbin'
include { TAXBIN_ASSIGN as GRAPHBIN_SEEDS } from '../modules/local/taxbin_assign'
include { OUTPUT_DOCUMENTATION  } from '../modules/local/output_documentation'
include { GET_SOFTWARE_VERSIONS } from '../modules/local/get_software_versions/main'

include { METACOMPASS           } from '../modules/local/metacompass'
include { QUICKMERGE            } from '../modules/local/quickmerge'
include { RAGTAG                } from '../modules/local/ragtag'

/** subworkflow */
include { VG                    } from '../subworkflows/local/vg'
include { TAXBIN                } from '../subworkflows/local/taxbin'
include { DCVBIN                } from '../subworkflows/local/dcvbin'
include { FILTER_CONTIGS        } from '../modules/local/filter_contigs'
include { TAXVAMB_SEQUENCE     } from '../modules/local/taxvamb_sequence'
include { QUICKBIN             } from '../modules/local/quickbin'
include { METABULI_CONTIG_TAXONOMY } from '../subworkflows/local/metabuli_contig_taxonomy'
include { MC_BIN_DOMAIN        } from '../modules/local/mc_bin_domain'
include { MC_BIN_COLLECT       } from '../modules/local/mc_bin_collect'
include { MC_SKANI_DEREP       } from '../modules/local/mc_skani_derep'
include { MC_DAS_TOOL          } from '../modules/local/mc_das_tool'

workflow SCGS {
    main:
    BooleanParams.validate(params)
    /*
 * SET UP CONFIGURATION VARIABLES
 */

// default values
params.reads = null
params.assemblies = null
params.fasta = false
params.outdir = "./results"
params.awsregion = "eu-west-1"
params.awsqueue = "default"
params.config_profile_description = null
params.config_profile_contact = null
params.config_profile_url = null
params.email = null
params.maxMultiqcEmailFileSize = 25 * 1024 * 1024
params.genomes = [:]
params.genome = false
params.gff = false
params.vcf = false
params.graph_vcf = null
params.genomad_db = null
params.nt_db = null
params.uniprot_db = null
params.uniprot_taxids = null
params.kraken1_db = null
params.kraken2_db = null
params.blob_db = null
params.krona_db = null
params.eggnog_db = null
params.eukcc_db = null
params.checkm2_db = null
params.gtdb = null
params.mgpg_db = null
params.coreGenesFile = null
params.host_ref = null
params.kofam_profile = null
params.kofam_kolist = null
params.multiqc_config = "$baseDir/assets/multiqc_config.yml"
params.clip_r1 = 0
params.clip_r2 = 0
params.three_prime_clip_r1 = 0
params.three_prime_clip_r2 = 0
params.readPaths = null
params.refs_fna = null
ass = BooleanParams.value(params, 'ass')
params.fcs_adaptor_mode = null
params.fcs_adaptor_min_length = 1000
params.mdmcleaner = false
params.mdmcleaner_db = null
params.genus = null
params.evalue = 1e-25
params.blockSize = 2.0
params.genusName = null
if (!params.containsKey('helixer_modle_file')) params.helixer_modle_file = null
params.metaeuk_db = null
params.augustus_species = "saccharomyces"
params.pointfinder_species = "escherichia_coli"
params.split_bac_level = "genus"
params.split_euk_level = "genus"

scgs_mode = params.mode == null ? 'sc' : params.mode
if (!(scgs_mode in ['bulk', 'sc', 'mc'])) {
    exit 1, "--mode must be bulk, sc, or mc (got: ${scgs_mode})"
}
bulk_mode = scgs_mode == 'bulk'
sc_mode = scgs_mode == 'sc'
mc_mode = scgs_mode == 'mc'
import_assemblies = params.assemblies != null
if (import_assemblies && !bulk_mode) exit 1, '--assemblies requires SCGS --mode bulk'
if (import_assemblies && (params.reads != null || params.readPaths != null)) {
    exit 1, '--assemblies cannot be combined with --reads or --readPaths'
}
run_spades = ass && !import_assemblies
analyse_assemblies = run_spades || import_assemblies

pasa_enabled = sc_mode && ass && params.refs_fna
vg_enabled = sc_mode && params.fasta && params.vcf
acdc_enabled = sc_mode && BooleanParams.value(params, 'acdc') && params.kraken1_db
bulk_ass_mode = params.bulk_ass_mode
if (!(bulk_ass_mode in ['isolate', 'careful', 'meta'])) {
    exit 1, "--bulk_ass_mode must be isolate, careful, or meta (got: ${bulk_ass_mode})"
}
bulk_species_options = BulkSpeciesParams.validate(params, scgs_mode)
mc_binning = [:]
mc_methods = []
if (mc_mode) {
    if (!ass) exit 1, '--mode mc requires --ass true for per-sample assembly and binning'
    mc_binning = McBinningParams.resolve(params)
    mc_methods = mc_binning.issues.findAll { _method, issues -> issues.isEmpty() }.keySet().toList()
    if (BooleanParams.value(params, 'quickbin')) mc_methods << 'QuickBin'
    if (bulk_species_options && !('TaxBin' in mc_methods)) {
        exit 1, "SCGS --bulk_abundance requires TaxBin with contig taxonomy (${mc_binning.issues.TaxBin.join(', ')})."
    }
    def unavailable = mc_binning.issues.findAll { _method, issues -> issues }
        .collect { method, issues -> "${method} unavailable (${issues.join(', ')})" }
    if (!mc_methods) {
        exit 1, "--mode mc requires at least one available binning method.\n${unavailable.join('\n')}\nQuickBin disabled (enable --quickbin)"
    }
    unavailable.each { log.warn(it) }
    if ('TaxBin' in mc_methods && mc_binning.eukcc_issue) {
        log.warn "TaxBin eukaryotic bins will have no quality estimate (${mc_binning.eukcc_issue})."
    }
}
taxbin_enabled = 'TaxBin' in mc_methods
dcvbin_enabled = 'DCVBin' in mc_methods
taxvamb_enabled = 'TaxVAMB' in mc_methods
quickbin_enabled = 'QuickBin' in mc_methods
bulk_abundance = bulk_species_options ? file(params.bulk_abundance, glob: false, checkIfExists: true) : null
if (bulk_abundance && !bulk_abundance.isFile()) exit 1, '--bulk_abundance must be a TSV file'

// Check if genome exists in the config file
if (params.genomes && params.genome && !params.genomes.containsKey(params.genome)) {
    exit 1, "The provided genome '${params.genome}' is not available in the iGenomes file. Currently the available genomes are ${params.genomes.keySet().join(", ")}"
}

// Configurable reference genomes
fasta = params.genome ? params.genomes[ params.genome ].fasta ?: false : false
if (params.fasta) {
    fasta = file(params.fasta)
    if( !fasta.exists() ) exit 1, "Fasta file not found: ${params.fasta}"
}

gff = params.genome ? params.genomes[ params.genome ].gtf ?: false : false
if (params.gff) {
    gff = file(params.gff)
    if( !gff.exists() ) exit 1, "GFF file not found: ${params.gff}"
}

graph_vcf = false
if (vg_enabled) {
    graph_vcf = file(params.vcf)
    if ( !graph_vcf.exists()) exit 1, "VCF file to construct graph not found: ${params.vcf}"
} else {
    graph_vcf = file("/dev/null")
}

single_end = BooleanParams.value(params, 'single_end')
if (run_spades && bulk_mode && bulk_ass_mode == 'meta' && single_end) {
    exit 1, '--bulk_ass_mode meta requires paired-end reads'
}

euk = false
if (BooleanParams.value(params, 'fungus') || BooleanParams.value(params, 'euk')) {
    euk = true
}

mdmcleaner_enabled = BooleanParams.value(params, 'mdmcleaner')
sag_auto_decontam = BooleanParams.value(params, 'sag_auto_decontam')
fcs_gx_enabled = BooleanParams.value(params, 'fcs_gx')
if (fcs_gx_enabled && (!analyse_assemblies || !(bulk_mode || sag_auto_decontam))) {
    exit 1, '--fcs_gx requires assembly with --mode bulk or --sag_auto_decontam'
}
if (sag_auto_decontam && (!ass || euk || scgs_mode != 'sc')) {
    exit 1, '--sag_auto_decontam requires --mode sc and --ass true. Omit --euk and --fungus for automatic domain classification.'
}
if (bulk_mode && mdmcleaner_enabled) {
    exit 1, 'Bulk mode supports only --fcs_gx for biological decontamination'
}
if (mdmcleaner_enabled && (!ass || euk || scgs_mode != 'sc')) {
    exit 1, '--mdmcleaner requires prokaryotic SAG assembly with --mode sc and --ass true'
}
mdmcleaner_db = null
if (mdmcleaner_enabled && !sag_auto_decontam && !params.mdmcleaner_db) {
    exit 1, '--mdmcleaner requires --mdmcleaner_db'
}
if (mdmcleaner_enabled && params.mdmcleaner_db) {
    mdmcleaner_db = file(params.mdmcleaner_db)
    if (!mdmcleaner_db.resolve('gtdb').isDirectory()) {
        exit 1, "--mdmcleaner_db must contain the MDMcleaner gtdb database directory: ${params.mdmcleaner_db}"
    }
}

fcs_gx_db = null
fcs_gx_taxids = [:]
if (fcs_gx_enabled) {
    if (bulk_mode && (!params.fcs_gx_db || !params.fcs_gx_taxids)) {
        exit 1, '--fcs_gx in bulk mode requires --fcs_gx_db and --fcs_gx_taxids'
    }
    if (params.fcs_gx_db) {
        fcs_gx_db = file(params.fcs_gx_db, glob: false)
        if (!fcs_gx_db.resolve('all.gxi').isFile()) {
            exit 1, "--fcs_gx_db must contain the FCS-GX all.gxi index: ${fcs_gx_db}"
        }
    }
    if (params.fcs_gx_taxids) {
        def sheet = file(params.fcs_gx_taxids, glob: false, checkIfExists: true)
        def lines = sheet.readLines()
        if (!lines || lines.first() != 'sample\ttaxid') {
            exit 1, '--fcs_gx_taxids requires a tab-separated header with sample and taxid'
        }
        lines.drop(1).findAll { line -> line.trim() }.each { line ->
            def fields = line.split('\t', -1).collect { value -> value.trim() }
            if (fields.size() != 2 || !fields[0] || !(fields[1] ==~ /[1-9][0-9]*/) ||
                fcs_gx_taxids.containsKey(fields[0])) {
                error "Invalid or duplicate entry in --fcs_gx_taxids: ${line}"
            }
            fcs_gx_taxids[fields[0]] = fields[1]
        }
    }
}

// Configurable genomad database
genomad_db = false
if (params.genomad_db) {
    genomad_db = file(params.genomad_db)
    if( !genomad_db.exists() ) exit 1, "Genomad database not found: ${params.genomad_db}"
} else {
    genomad_db = file("/dev/null")
}

// Configurable BLAST nucleotide database
nt_db = false
if (mc_mode) {
    nt_db = mc_binning.nt_db
} else if (params.nt_db) {
    nt_db = file(params.nt_db)
    if( !nt_db.exists() ) exit 1, "BLAST database directory not found: ${params.nt_db}"
} else {
    nt_db = file("/dev/null")
}

// Configurable uniprot proteomes database
uniprot_db = false
if (params.uniprot_db) {
    uniprot_db = file(params.uniprot_db)
    if ( !uniprot_db.exists() ) exit 1, "Uniprot proteomes database not found: ${params.uniprot_db}"
} else {
    uniprot_db = file("/dev/null")
}

// Prefer MetaEuk when its protein FASTA or MMseqs2 database is available.
helixer_model = false
metaeuk_db = false
gene_predictor = 'augustus'
if (params.helixer_modle_file) {
    helixer_model = file(params.helixer_modle_file, glob: false)
    if (!helixer_model.exists() || !helixer_model.isFile()) {
        exit 1, "Helixer model file not found: ${params.helixer_modle_file}"
    }
    gene_predictor = 'helixer'
} else if (params.metaeuk_db) {
    metaeuk_db = file(params.metaeuk_db, glob: false)
    if (!metaeuk_db.exists() || (!metaeuk_db.isFile() && !metaeuk_db.isDirectory())) {
        exit 1, "MetaEuk database must be a FASTA file or directory: ${params.metaeuk_db}"
    }
    gene_predictor = 'metaeuk'
}

//uniprot_taxids
uniprot_taxids = false
if (params.uniprot_taxids) {
    uniprot_taxids = file(params.uniprot_taxids)
    if ( !uniprot_taxids.exists() ) exit 1, "Uniprot proteomes seq2tax mapping file not found: ${params.uniprot_taxids}"
} else {
    uniprot_taxids = file("/dev/null")
}

// Configurable kraken database
kraken1_db = false
if (acdc_enabled) {
    kraken1_db = file(params.kraken1_db)
    if( !kraken1_db.exists() ) exit 1, "Kraken v1 database not found: ${params.kraken1_db}"
} else {
    kraken1_db = file("/dev/null")
}

kraken2_db = false
if (params.kraken2_db) {
    kraken2_db = file(params.kraken2_db)
    if( !kraken2_db.exists() ) exit 1, "Kraken v2 database not found: ${params.kraken2_db}"
} else {
    kraken2_db = file("/dev/null")
}

// Configurable Blobtools nodesDB.txt
blob_db = false
if (mc_mode) {
    blob_db = mc_binning.blob_db
} else if (params.blob_db) {
    blob_db = file(params.blob_db)
    if( !blob_db.exists() ) exit 1, "Blobtools nodesDB.txt not found: ${params.blob_db}"
} else {
    blob_db = file("/dev/null")
}

// Configurable Krona taxonomy.tab
krona_db = false
if (params.krona_db) {
    krona_db = file(params.krona_db)
    if( !krona_db.exists() ) exit 1, "Krona taxonomy.tab not found: ${params.krona_db}"
}

// Configurable eggNOG database
eggnog_db = false
if (params.eggnog_db) {
    eggnog_db = file(params.eggnog_db)
    if( !eggnog_db.exists() ) exit 1, "EggNOG database not found: ${params.eggnog_db}"
} else {
    eggnog_db = file("/dev/null")
}

// Configure EukCC database
eukcc_db = false
if (mc_mode) {
    eukcc_db = mc_binning.eukcc_db
} else if (params.eukcc_db) {
    eukcc_db  = file(params.eukcc_db)
    if ( !eukcc_db.isDirectory() ) exit 1, "EukCC database directory not found: ${params.eukcc_db}"
} else {
    eukcc_db = channel.empty()
}

// Configure Checkm2 database
checkm2_db = false
if (params.checkm2_db) {
    checkm2_db  = file(params.checkm2_db)
    if ( !checkm2_db.exists() ) exit 1, "CheckM2 database not found: ${params.checkm2_db}"
} else {
    checkm2_db = file("/dev/null")
}

// Configure GTDB database
gtdb = false
if (params.gtdb) {
    gtdb  = file(params.gtdb)
    if ( !gtdb.exists() ) exit 1, "GTDB database not found: ${params.gtdb}"
    if (bulk_abundance && !gtdb.isDirectory()) exit 1, '--gtdb must be a GTDB-Tk database directory for --bulk_abundance'
} else {
    gtdb = file("/dev/null")
}
gtdb_enabled = BooleanParams.value(params, 'gtdbtk') && params.gtdb
annotation_options = !euk && analyse_assemblies ? ProkaryoticAnnotationParams.resolve(params, log, gtdb_enabled && gtdb.isDirectory()) : [:]

// Configure pangenome database
mgpg_db = false
if (params.mgpg_db) {
    mgpg_db  = file(params.mgpg_db)
    if ( !mgpg_db.exists() ) exit 1, "Graph pangenome database not found: ${params.mgpg_db}"
} else {
    mgpg_db = file("/dev/null")
}

// Configure core genes file
coreGenesFile = false
if (params.coreGenesFile) {
    coreGenesFile  = file(params.coreGenesFile)
    if ( !coreGenesFile.exists() ) exit 1, "Core genes file not found: ${params.coreGenesFile}"
} else {
    coreGenesFile = file("/dev/null")
}

// Configure reference sequence
host_ref = false
if (params.host_ref) {
    host_ref  = file(params.host_ref)
    if ( !host_ref.exists() ) exit 1, "Host reference file not found: ${params.host_ref}"
} else {
    if (BooleanParams.value(params, 'bbmap')) exit 1, "Host reference file not set"
}

// Configure KOfam search database
kofam_profile = false
if (params.kofam_profile) {
    kofam_profile = file(params.kofam_profile)
    if( !kofam_profile.exists() ) exit 1, "KOfam profile database not found: ${params.kofam_profile}"
} else {
    kofam_profile = file("/dev/null")
}

kofam_kolist = false
if (params.kofam_kolist) {
    kofam_kolist = file(params.kofam_kolist)
    if( !kofam_kolist.exists() ) exit 1, "KOfam ko_list file not found: ${params.kofam_kolist}"
} else {
    kofam_kolist = file("/dev/null")
}

custom_runName = workflow.runName

if(workflow.profile == 'awsbatch') {
    // AWSBatch sanity checking
    if (!params.awsqueue || !params.awsregion) exit 1, "Specify correct --awsqueue and --awsregion parameters on AWSBatch!"
    if (!workflow.workDir.startsWith('s3') || !params.outdir.startsWith('s3')) exit 1, "Specify S3 URLs for workDir and outdir parameters on AWSBatch!"
    // Check workDir/outdir paths to be S3 buckets if running on AWSBatch
    // related: https://github.com/nextflow-io/nextflow/issues/813
    if (!workflow.workDir.startsWith('s3:') || !params.outdir.startsWith('s3:')) exit 1, "Workdir or Outdir not on S3 - specify S3 Buckets for each to run on AWSBatch!"
}

// Stage config files
ch_multiqc_config = channel.fromPath(params.multiqc_config, checkIfExists: true)
ch_multiqc_custom_config = channel.empty()
ch_multiqc_logo = channel.empty()
ch_output_docs = channel.fromPath("$baseDir/docs/output.md")


// mode
denovo = import_assemblies || !((params.genome && params.genomes[ params.genome ].bowtie2) || params.fasta)
bowtie2 = params.genome ? params.genomes[ params.genome ].bowtie2 ?: false : false


/*
 * Create a channel for input read files
 */
read_pattern = params.reads ?: "data/*{1,2}.fastq.gz"
if (import_assemblies) {
    assembly_sheet = file(params.assemblies, glob: false, checkIfExists: true).toAbsolutePath()
    if (!assembly_sheet.isFile()) error '--assemblies must be a CSV file'
    imported_contigs = channel.value(assembly_sheet).splitCsv(strip: true, quote: '"').toList().flatMap { rows ->
        if (!rows || rows.first() != ['sample', 'assembly'] || rows.size() < 2) {
            error '--assemblies requires a sample,assembly header and at least one sample'
        }
        def samples = [] as Set
        rows.drop(1).collect { row ->
            if (row.size() != 2 || !(row[0] ==~ /[A-Za-z0-9][A-Za-z0-9_.-]*/) || !row[1]) {
                error "Invalid --assemblies row: ${row}. Expected a sample ID and an assembly path."
            }
            def sample = row[0]
            if (!samples.add(sample)) error "Duplicate sample in --assemblies: ${sample}"
            def assembly = row[1].contains('://') ? file(row[1], glob: false) : assembly_sheet.parent.resolve(row[1]).normalize()
            if (!assembly.isFile() || (assembly.toUri().scheme == 'file' && !java.nio.file.Files.isReadable(assembly))) {
                error "Assembly for ${sample} must be a readable FASTA file: ${assembly}"
            }
            tuple([id: sample, assembly_source: assembly.toUri().toString()], assembly)
        }
    }
} else if(params.readPaths){
    if(single_end){
        read_files_fastqc = channel.from(params.readPaths, checkIfExists: false)
            .map { row -> def meta=[:];
                    meta.id = row[0];
                    meta.single_end = single_end;
                    [meta, [file(row[1][0]), file(row[1][1])]]}
            .ifEmpty { exit 1, "params.readPaths was empty - no input files supplied" }
        read_files_trimming = read_files_fastqc
    } else {
        read_files_fastqc = channel.from(params.readPaths)
            .map { row -> def meta=[:];
                    meta.id = row[0];
                    meta.single_end = single_end;
                    [meta, [file(row[1][0]), file(row[1][1])]]}
            .ifEmpty { exit 1, "params.readPaths was empty - no input files supplied" }
        read_files_trimming = read_files_fastqc
    }
} else {
    if (single_end) {
        read_files_fastqc = channel.fromFilePairs(read_pattern, size:1, checkIfExists: false)
            .map { it ->
                def meta = [:];
                meta.id = it[0].replaceFirst(~/\.[^\.]+$/, '');
                meta.single_end = single_end;
                [meta, [file(it[1][0])]]}
        read_files_trimming = read_files_fastqc

    } else {
        read_files_fastqc = channel.fromFilePairs(read_pattern, size:2, checkIfExists: false)
            .map { it ->
                def meta = [:];
                meta.id = it[0].replaceFirst(~/\.[^\.]+$/, '');
                meta.single_end = single_end;
                [meta, [file(it[1][0]), file(it[1][1])]]}
        read_files_trimming = read_files_fastqc
    }
}

if (import_assemblies) {
    imported_contigs = imported_contigs.map { meta, assembly ->
        Provenance.recordSample(meta.id.toString(), [assembly])
        tuple(meta, assembly)
    }
} else {
    read_files_fastqc = read_files_fastqc.map { meta, reads ->
        Provenance.recordSample(meta.id.toString(), reads)
        tuple(meta, reads)
    }
    read_files_trimming = read_files_fastqc
}

refs_fna = []
panta_db = channel.empty()
if (pasa_enabled) {
    def references = file(params.refs_fna, checkIfExists: true)
    if (references instanceof Path && references.isDirectory()) {
        panta_db = references
    } else {
        refs_fna = references instanceof List ? references : [references]
    }
}

summary = [:]

    if (mc_mode) summary['Binning methods'] = mc_methods.join(', ')
    if (import_assemblies) summary['Assemblies'] = params.assemblies
    if (analyse_assemblies) {
        if (bulk_mode && run_spades) summary['Bulk assembly mode'] = bulk_ass_mode
        if (!mc_mode || taxbin_enabled || euk) {
            def predictor_label = gene_predictor == 'helixer' ? 'Helixer' : (gene_predictor == 'metaeuk' ? 'MetaEuk' : 'AUGUSTUS')
            summary['Genome annotation'] = sag_auto_decontam ? "By SAG domain (${predictor_label} or ${annotation_options.summary})" :
                (euk ? predictor_label : annotation_options.summary)
        }
    }
    if (mdmcleaner_db) summary['MDMcleaner database'] = mdmcleaner_db
    if (sag_auto_decontam) {
        summary['SAG domain classification'] = 'Whokaryote + Tiara'
    }
    if (fcs_gx_db) summary['FCS-GX database'] = fcs_gx_db
    display_header(summary, custom_runName, single_end, scgs_mode, read_pattern)
    ch_published = channel.empty()
    ch_multiqc_files = channel.empty()
    ch_multiqc_remap = channel.empty()
    ch_multiqc_eggnog = channel.empty()
    ch_multiqc_kofam = channel.empty()

    // FASTQC
    ch_multiqc_fastqc = channel.empty()
    ch_vendor_versions = channel.empty()
    if (!import_assemblies) {
        FASTQC(read_files_fastqc)
        ch_vendor_versions = FASTQC.out.versions
        ch_multiqc_fastqc = FASTQC.out.zip
        ch_published = ch_published.mix(FASTQC.out.html.map { meta, reports ->
            [destination: 'fastqc', artifact_id: 'fastqc_report', sample_id: meta.id, single_end: meta.single_end, files: reports]
        })
        ch_published = ch_published.mix(FASTQC.out.zip.map { meta, reports ->
            [destination: 'fastqc/zips', artifact_id: 'fastqc_archive', sample_id: meta.id, single_end: meta.single_end, files: reports]
        })
    }

    // SAVE_REFERENCE
    if (!import_assemblies && params.fasta) {
        if ( params.gff ) {
            save_reference = SAVE_REFERENCE(fasta, gff)
        } else {
            save_reference = SAVE_REFERENCE(fasta, file("/dev/null"))
        }
        if (params.gff) {
            ch_published = ch_published.mix(save_reference.map { result -> [destination: 'reference', files: [result.fa, result.gff, result.bed, result.gc_bed, result.gc_skew_bed, result.genes_bed]] })
        }
    }

    if (!denovo && bowtie2) {
        bowtie2_index = [bowtie2, file(bowtie2)]
    } else if (!denovo && params.fasta) {
        def fasta_meta = params.fasta - ~/(\.fasta)?(\.fna)?(\.fa)?$/
        BOWTIE2_BUILD ( [fasta_meta, fasta] )
        bowtie2_index = BOWTIE2_BUILD.out.index
    }
    // TRIM_GALORE
    trimmed_reads = channel.empty()
    ch_multiqc_trim_log = channel.empty()
    ch_multiqc_trim_zip = channel.empty()
    if (!import_assemblies && BooleanParams.value(params, 'notrim')) {
        if (BooleanParams.value(params, 'bbmap')) {
            bbmap_align = BBMAP_ALIGN(read_files_trimming, host_ref)
            trimmed_reads = bbmap_align.map { result -> tuple(result.meta, result.clean_fastq) }
            ch_multiqc_files = ch_multiqc_files.mix(bbmap_align.map { result -> result.mqc })
            if (BooleanParams.value(params, 'saveTrimmed')) {
                ch_published = ch_published.mix(bbmap_align.map { result -> [destination: 'remove_hostReads', files: [result.clean_fastq, result.log]] })
            }
        } else {
            trimmed_reads = read_files_trimming
        }
    } else if (!import_assemblies) {
        trimgalore = TRIMGALORE(read_files_trimming)
        ch_multiqc_trim_log = trimgalore.map { result -> tuple(result.meta, result.logs) }
        ch_multiqc_trim_zip = trimgalore.map { result -> tuple(result.meta, result.fastqc) }
        trimgalore_reads = trimgalore.map { result ->
            def reads = result.meta.single_end ? [result.single_read] : [result.read1, result.read2]
            tuple(result.meta, reads)
        }
        ch_published = ch_published.mix(trimgalore.map { result -> [destination: "trim_galore/${result.meta.id}", files: result.fastqc] })
        ch_published = ch_published.mix(trimgalore.map { result -> [destination: "trim_galore/${result.meta.id}", files: result.logs] })
        if (BooleanParams.value(params, 'saveTrimmed')) {
            ch_published = ch_published.mix(trimgalore_reads.map { _meta, reads -> [destination: 'trim_galore', files: reads] })
        }
        if (BooleanParams.value(params, 'bbmap')) {
            bbmap_align = BBMAP_ALIGN(trimgalore_reads, host_ref)
            trimmed_reads = bbmap_align.map { result -> tuple(result.meta, result.clean_fastq) }
            ch_multiqc_files = ch_multiqc_files.mix(bbmap_align.map { result -> result.mqc })
            if (BooleanParams.value(params, 'saveTrimmed')) {
                ch_published = ch_published.mix(bbmap_align.map { result -> [destination: 'remove_hostReads', files: [result.clean_fastq, result.log]] })
            }
        } else {
            trimmed_reads = trimgalore_reads
        }
    }

    // KRAKEN
    ch_multiqc_kraken = channel.empty()
    if (!import_assemblies && BooleanParams.value(params, 'kraken') && params.kraken2_db != null) {
        if (!krona_db) {
            krona_download = KTUPDATETAXONOMY()
            krona_db = krona_download.map { result -> result.taxonomy }
        }
        kraken = KRAKEN(
            trimmed_reads,
            kraken2_db,
            krona_db
        )
        umap = UMAP(kraken.map { result -> result.tda }.collect().filter { it -> it.size() >= 4 })
        ch_multiqc_files = ch_multiqc_files.mix(umap.map { result -> result.mqc })
        ch_multiqc_kraken = kraken.map { result -> tuple(result.meta, result.report) }
        ch_published = ch_published.mix(kraken.map { result -> [destination: 'kraken2', files: result] })
        ch_published = ch_published.mix(umap.map { result -> [destination: 'umap', files: result] })
    }

    // SATURATION
    if (!import_assemblies && BooleanParams.value(params, 'saturation')) {
        saturation = SATURATION(trimmed_reads)
        ch_multiqc_files = ch_multiqc_files.mix(saturation.map { result -> result.mqc })
        ch_published = ch_published.mix(saturation.map { result -> [destination: 'saturation', files: [result.pdf, result.csv]] })
    }

    // ALIGN
    ch_multiqc_bowtie2 = channel.empty()
    if (denovo == false) {
        bowtie2_align = BOWTIE2_ALIGN(
            trimmed_reads,
            bowtie2_index,
            false,
            true
        )
        bb_bam = bowtie2_align.map { result -> tuple(result.meta, result.bam) }
        ch_multiqc_bowtie2 = bowtie2_align.map { result -> result.log }
        if (BooleanParams.value(params, 'saveAlignedIntermediates')) {
            ch_published = ch_published.mix(bowtie2_align.map { result -> [destination: 'bowtie2', files: result] })
        }
    }

    // VG
    if (vg_enabled) {
        vg = VG (
            fasta,
            trimmed_reads,
            graph_vcf
        )
        ch_published = ch_published.mix(vg.published)
        ch_multiqc_files = ch_multiqc_files.mix(vg.mqc)
    }

    ch_multiqc_samtools = channel.empty()
    ch_multiqc_preseq   = channel.empty()
    ch_multiqc_qualimap = channel.empty()
    quast_bam = channel.empty()
    quast_bai = channel.empty()
    if (!import_assemblies && params.fasta) {
        ch_samtools_input = bb_bam.combine(save_reference.map { result -> result.bed })
        samtools = SAMTOOLS(ch_samtools_input)
        quast_bam = samtools.map { result -> tuple(result.meta, result.bam) }
        quast_bai = samtools.map { result -> tuple(result.meta, result.bai) }
        ch_samtools_bed = samtools.map { result -> tuple(result.meta, result.bed) }
        ch_multiqc_samtools = samtools.map { result -> tuple(result.meta, result.stats) }
        ch_published = ch_published.mix(samtools.map { result -> [destination: 'bowtie2/stats', files: result.stats] })
        ch_published = ch_published.mix(samtools.map { result -> [destination: 'bowtie2', files: [result.txt, result.pdf]] })
        if (BooleanParams.value(params, 'saveAlignedIntermediates')) {
            ch_published = ch_published.mix(samtools.map { result -> [destination: 'bowtie2', files: [result.bam, result.bai, result.bed]] })
        }

        preseq = PRESEQ(ch_samtools_bed)
        ch_multiqc_preseq = preseq.map { result -> tuple(result.meta, result.results) }
        ch_published = ch_published.mix(preseq.map { result -> [destination: '.', files: result.results] })

        if ( params.gff ) {
            QUALIMAP_BAMQC (
                quast_bam,
                gff
            )
            ch_vendor_versions = ch_vendor_versions.mix(QUALIMAP_BAMQC.out.versions)
            ch_multiqc_qualimap = QUALIMAP_BAMQC.out.results
            ch_published = ch_published.mix(QUALIMAP_BAMQC.out.results.map { result -> [destination: 'qualimap_bamqc', files: result] })
            ch_published = ch_published.mix(QUALIMAP_BAMQC.out.versions.map { result -> [destination: 'qualimap_bamqc', files: result] })
        }
        if (sc_mode && BooleanParams.value(params, 'snv')) {
            ch_indelrealign_input = quast_bam.map { meta, bam -> tuple(meta, bam, fasta) }
            indelrealign = INDELREALIGN(ch_indelrealign_input)
            ch_indelrealign_bam = indelrealign.map { result -> tuple(result.meta, result.bam) }
            ch_indelrealign_bai = indelrealign.map { result -> tuple(result.meta, result.bai) }
            ch_published = ch_published.mix(indelrealign.map { result -> [destination: 'gatk', files: result] })
            monovar = MONOVAR(
                ch_indelrealign_bam.collect { entry -> entry[1] },
                ch_indelrealign_bai.collect { entry -> entry[1] },
                fasta
            )
            ch_multiqc_files = ch_multiqc_files.mix(monovar.map { result -> result.mqc })
            ch_published = ch_published.mix(monovar.map { result -> [destination: 'monovar', files: result.vcf] })
            if ( BooleanParams.value(params, 'doubletd') ) {
                doubletd = DOUBLETD(monovar.map { result -> result.vcf })
                ch_multiqc_files = ch_multiqc_files.mix(doubletd.map { result -> result.mqc })
                ch_published = ch_published.mix(doubletd.map { result -> [destination: 'doubletd', files: result] })
            }
        }
        if (sc_mode && BooleanParams.value(params, 'cnv') && !single_end) {
            aneufinder = ANEUFINDER(
                quast_bam.collect { entry -> entry[1] },
                quast_bai.collect { entry -> entry[1] }
            )
            ch_multiqc_files = ch_multiqc_files.mix(aneufinder.map { result -> result.mqc })
            ch_published = ch_published.mix(aneufinder.map { result -> [destination: 'aneufinder', files: result] })
        }
        ch_circlize_input = ch_samtools_bed.combine(save_reference.map { result -> result.bed })
        circlize = CIRCLIZE(ch_circlize_input)
        ch_published = ch_published.mix(circlize.map { result -> [destination: 'circlize', files: result.bed] })
    }

    // ASSEMBLY
    ctg1000 = channel.empty()
    ctg = channel.empty()
    prokaryotic_ctg = channel.empty()
    eukaryotic_ctg = channel.empty()
    ch_multiqc_spades = channel.empty()
    fcs_options = analyse_assemblies ? FcsAdaptorParams.resolve(params, euk ? 'euk' : 'prok') : null
    if (run_spades) {
        // NORMALIZE
        if ( BooleanParams.value(params, 'no_normalize') ) {
            trimmed_reads.set{ normalized_reads }
        } else {
            /**
            NORMALIZE(trimmed_reads)
            normalized_reads = NORMALIZE.out.reads
            */
            bbnorm = BBNORM(trimmed_reads)
            normalized_reads = bbnorm.map { result ->
                def reads = result.meta.single_end ? [result.single_fastq] : [result.fastq1, result.fastq2]
                tuple(result.meta, reads)
            }
        }

        spades = SPADES(normalized_reads)
        ch_multiqc_spades = spades.map { result -> result.scgs_mqc_tsv }
        ch_published = ch_published.mix(spades.map { result -> [destination: 'spades', files: result] })
        contig = spades.map { result -> tuple(result.meta, result.contig) }
        contig_path = spades.map { result -> tuple(result.meta, result.contig_path) }
        contig_graph = spades.map { result -> tuple(result.meta, result.contig_graph) }
    }
    if (analyse_assemblies) {
        def assembly_layout = import_assemblies ? 'imported' : 'spades'
        fcs_assembly = FCS_FCSADAPTOR(
            import_assemblies ? imported_contigs : contig,
            fcs_options.mode, fcs_options.min_length, assembly_layout
        )
        ctg1000_denovo = fcs_assembly.map { result -> tuple(result.meta, result.cleaned_assembly) }
        ctg_denovo = import_assemblies ? ctg1000_denovo : fcs_assembly.map { result -> tuple(result.meta, result.compact_assembly) }
        ch_multiqc_files = ch_multiqc_files.mix(fcs_assembly.map { result -> result.mqc })
        ch_published = ch_published.mix(fcs_assembly.flatMap { result ->
            def destination = "fcs_adaptor/${result.meta.id}/${assembly_layout}"
            def artifact = [
                destination: destination,
                artifact_id: import_assemblies ? 'cleaned_imported_assembly' : 'cleaned_spades_assembly',
                sample_id: result.meta.id,
                files: result.cleaned_assembly
            ]
            if (import_assemblies) artifact.source_path = result.meta.assembly_source
            [
                artifact,
                [destination: destination, files: [result.compact_assembly, result.adaptor_report, result.log, result.pipeline_args, result.skipped_trims, result.mqc]]
            ]
        })

        if (pasa_enabled) {
            if (refs_fna) {
                panta = PANTA(channel.fromList(refs_fna).collect())
                panta_db = panta.map { result -> result.db }
                ch_published = ch_published.mix(panta.map { result -> [destination: 'pasa', files: result] })
            }
            pasa = PASA(spades.map { result -> tuple(result.meta, result.assembly) }, panta_db)
            ch_multiqc_files = ch_multiqc_files.mix(pasa.map { result -> result.mqc })
            ch_published = ch_published.mix(pasa.map { result -> [destination: 'pasa', files: [result.scaffolds, result.ctg1000, result.ctg]] })
            fcs_pasa = FCS_FCSADAPTOR_PASA(
                pasa.map { result -> tuple(result.meta, result.scaffolds) },
                fcs_options.mode,
                fcs_options.min_length,
                'pasa'
            )
            ctg1000 = fcs_pasa.map { result -> tuple(result.meta, result.cleaned_assembly) }
            ctg = fcs_pasa.map { result -> tuple(result.meta, result.compact_assembly) }
            ch_multiqc_files = ch_multiqc_files.mix(fcs_pasa.map { result -> result.mqc })
            ch_published = ch_published.mix(fcs_pasa.flatMap { result ->
                def destination = "fcs_adaptor/${result.meta.id}/pasa"
                [
                    [destination: destination, artifact_id: 'cleaned_pasa_assembly', sample_id: result.meta.id, files: result.cleaned_assembly],
                    [destination: destination, files: [result.compact_assembly, result.adaptor_report, result.log, result.pipeline_args, result.skipped_trims, result.mqc]]
                ]
            })
        } else {
            ctg1000 = ctg1000_denovo
            ctg = ctg_denovo
        }

        if (sag_auto_decontam) {
            SAG_DECONTAMINATION(
                ctg1000, ctg,
                mdmcleaner_enabled, mdmcleaner_db,
                fcs_gx_enabled, fcs_gx_db, fcs_gx_taxids,
                pasa_enabled
            )
            ctg1000 = SAG_DECONTAMINATION.out.full
            ctg = SAG_DECONTAMINATION.out.compact
            prokaryotic_ctg = SAG_DECONTAMINATION.out.prokaryotes
            eukaryotic_ctg = SAG_DECONTAMINATION.out.eukaryotes
            ch_multiqc_files = ch_multiqc_files.mix(SAG_DECONTAMINATION.out.mqc)
            ch_published = ch_published.mix(SAG_DECONTAMINATION.out.published)
        } else if (mdmcleaner_enabled) {
            mdmcleaner = MDMCLEANER(ctg1000, mdmcleaner_db, pasa_enabled)
            ctg1000 = mdmcleaner.map { result -> tuple(result.meta, result.cleaned_assembly) }
            ctg = mdmcleaner.map { result -> tuple(result.meta, result.compact_assembly) }
            ch_multiqc_files = ch_multiqc_files.mix(mdmcleaner.map { result -> result.mqc })
            ch_published = ch_published.mix(mdmcleaner.map { result ->
                [destination: "mdmcleaner/${result.meta.id}", files: result]
            })
        } else if (bulk_mode && fcs_gx_enabled) {
            gx_input = ctg1000.map { meta, assembly ->
                def taxid = fcs_gx_taxids[meta.id.toString()]
                if (!taxid) error "Bulk sample ${meta.id} requires a target TaxID in --fcs_gx_taxids"
                tuple(meta, assembly, taxid)
            }
            fcs_gx = FCSGX(gx_input, fcs_gx_db, pasa_enabled)
            ctg1000 = fcs_gx.map { result -> tuple(result.meta, result.cleaned_assembly) }
            ctg = fcs_gx.map { result -> tuple(result.meta, result.compact_assembly) }
            ch_multiqc_files = ch_multiqc_files.mix(fcs_gx.map { result -> result.mqc })
            ch_published = ch_published.mix(fcs_gx.map { result ->
                [destination: "fcs_gx/${result.meta.id}", files: result]
            })
        }
    }

    prokaryotic_ctg = sag_auto_decontam ? prokaryotic_ctg : ctg
    eukaryotic_ctg = sag_auto_decontam ? eukaryotic_ctg : ctg

    // GENOMAD
    if ( BooleanParams.value(params, 'genomad') ) {
        GENOMAD_ENDTOEND(
            ctg,
            genomad_db
        )
        ch_vendor_versions = ch_vendor_versions.mix(GENOMAD_ENDTOEND.out.versions)
        ch_multiqc_files = ch_multiqc_files.mix(GENOMAD_ENDTOEND.out.mqc)
        ch_published = ch_published.mix(GENOMAD_ENDTOEND.out.aggregated_classification.map { result -> [destination: 'genomad', files: result] })
        ch_published = ch_published.mix(GENOMAD_ENDTOEND.out.taxonomy.map { result -> [destination: 'genomad', files: result] })
        ch_published = ch_published.mix(GENOMAD_ENDTOEND.out.provirus.map { result -> [destination: 'genomad', files: result] })
        ch_published = ch_published.mix(GENOMAD_ENDTOEND.out.compositions.map { result -> [destination: 'genomad', files: result] })
        ch_published = ch_published.mix(GENOMAD_ENDTOEND.out.calibrated_classification.map { result -> [destination: 'genomad', files: result] })
        ch_published = ch_published.mix(GENOMAD_ENDTOEND.out.plasmid_fasta.map { result -> [destination: 'genomad', files: result] })
        ch_published = ch_published.mix(GENOMAD_ENDTOEND.out.plasmid_genes.map { result -> [destination: 'genomad', files: result] })
        ch_published = ch_published.mix(GENOMAD_ENDTOEND.out.plasmid_proteins.map { result -> [destination: 'genomad', files: result] })
        ch_published = ch_published.mix(GENOMAD_ENDTOEND.out.plasmid_summary.map { result -> [destination: 'genomad', files: result] })
        ch_published = ch_published.mix(GENOMAD_ENDTOEND.out.virus_fasta.map { result -> [destination: 'genomad', files: result] })
        ch_published = ch_published.mix(GENOMAD_ENDTOEND.out.virus_genes.map { result -> [destination: 'genomad', files: result] })
        ch_published = ch_published.mix(GENOMAD_ENDTOEND.out.virus_proteins.map { result -> [destination: 'genomad', files: result] })
        ch_published = ch_published.mix(GENOMAD_ENDTOEND.out.virus_summary.map { result -> [destination: 'genomad', files: result] })
        ch_published = ch_published.mix(GENOMAD_ENDTOEND.out.versions.map { result -> [destination: 'genomad', files: result] })
    }

    // QUAST
    ch_multiqc_quast = channel.empty()
    ch_multiqc_quast_spades = channel.empty()
    if (denovo == false) {
        if (pasa_enabled) { // hybrid assembly, add quast for spades
            ch_ctgd_bam_bai = ctg_denovo.join(quast_bam).join(quast_bai).collect(flat: false)
            quast_ref0 = QUAST_REF0(
                fasta,
                gff,
                ch_ctgd_bam_bai.flatMap { entry -> entry }.map { entry -> entry[1] }.collect(),
                ch_ctgd_bam_bai.flatMap { entry -> entry }.map { entry -> entry[2] }.collect(),
                ch_ctgd_bam_bai.flatMap { entry -> entry }.map { entry -> entry[3] }.collect(),
                euk,
                BooleanParams.value(params, 'fungus'),
                "quast_spades"
            )
            ch_multiqc_quast_spades = quast_ref0.map { result -> result.tsv }
            ch_published = ch_published.mix(quast_ref0.map { result -> [destination: 'quast', files: result] })
        }
        ch_ctg_bam_bai = ctg.join(quast_bam).join(quast_bai).collect(flat: false)
        quast_ref = QUAST_REF(
            fasta,
            gff,
            ch_ctg_bam_bai.flatMap { entry -> entry }.map { entry -> entry[1] }.collect(),
            ch_ctg_bam_bai.flatMap { entry -> entry }.map { entry -> entry[2] }.collect(),
            ch_ctg_bam_bai.flatMap { entry -> entry }.map { entry -> entry[3] }.collect(),
            euk,
            BooleanParams.value(params, 'fungus'),
            "quast_ref"
        )
        ch_multiqc_quast = quast_ref.map { result -> result.tsv }
        ch_published = ch_published.mix(quast_ref.map { result -> [destination: 'quast', files: result] })
    } else {
        if (pasa_enabled) { // hybrid assembly, add quast for spades
            quast_denovo0 = QUAST_DENOVO0(
                ctg_denovo.collect { entry -> entry[1] },
                euk,
                BooleanParams.value(params, 'fungus'),
                1000,
                "quast_spades"
            )
            ch_multiqc_quast_spades = quast_denovo0.map { result -> result.tsv }
            ch_published = ch_published.mix(quast_denovo0.map { result -> [destination: 'quast', files: result] })
        }
        quast_denovo = QUAST_DENOVO(
            ctg.collect { entry -> entry[1] },
            euk,
            BooleanParams.value(params, 'fungus'),
            import_assemblies ? fcs_options.min_length : 1000,
            "quast_denovo"
        )
        ch_multiqc_quast = quast_denovo.map { result -> result.tsv }
        ch_published = ch_published.mix(quast_denovo.map { result -> [destination: 'quast', files: result] })
    }

    // CHECKM_LINEAGEWF
    ch_multiqc_checkm = channel.empty()
    if (!euk && !mc_mode) {
        checkm_lineagewf = CHECKM_LINEAGEWF(
            prokaryotic_ctg.collect { entry -> entry[1] },
            params.genus ? true : false
        )
        ch_multiqc_checkm = checkm_lineagewf.map { result -> result.mqc_tsv }
        ch_published = ch_published.mix(checkm_lineagewf.map { result -> [destination: 'CheckM', files: result] })
    }

    // CHECKM2
    ch_multiqc_checkm2 = channel.empty()
    if (!euk && BooleanParams.value(params, 'checkm2') && params.checkm2_db) {
        checkm2 = CHECKM2(
            prokaryotic_ctg.collect { entry -> entry[1] },
            'fasta',
            checkm2_db
        )
        ch_multiqc_checkm2 = checkm2.map { result -> result.mqc_tsv }
        ch_published = ch_published.mix(checkm2.flatMap { result -> [
            [destination: 'CheckM2', artifact_id: 'checkm2_report', files: result.txt],
            [destination: 'CheckM2', files: result.mqc_tsv]
        ] })
    }

    contig_taxonomy = channel.empty()
    if (mc_mode ? taxbin_enabled : BooleanParams.value(params, 'blastn') && params.nt_db) {
        // BLASTN
        blastn = BLASTN(
            ctg1000,
            nt_db,
            Float.valueOf(params.evalue.toString())
        )
        ch_published = ch_published.mix(blastn.map { result -> [destination: 'blob', files: result] })

        // DIAMOND_BLASTS
        diamond_blastx = DIAMOND_BLASTX(
            blastn.map { result -> tuple(result.meta, result.contigs) },
            blastn.map { result -> tuple(result.meta, result.nt) },
            uniprot_db,
            uniprot_taxids,
            params.uniprot_db != null
        )
        ch_published = ch_published.mix(diamond_blastx.map { result -> [destination: 'blob', files: result] })
        acdc_contigs = channel.empty()

        // BLOBTOOLS
        if (import_assemblies && BooleanParams.value(params, 'blob') && params.blob_db) {
            log.warn 'BlobTools coverage analysis requires reads or SPAdes coverage metadata. Skipping it for imported assemblies.'
        } else if (BooleanParams.value(params, 'blob') && params.blob_db) {
            if (BooleanParams.value(params, 'no_normalize') && !pasa_enabled) {
                ch_blob_input = diamond_blastx.map { result ->
                    tuple(result.meta, result.contigs, result.nt, result.uniprot, result.has_uniprot)
                }
                blobtools = BLOBTOOLS(ch_blob_input, blob_db)
                acdc_contigs = blobtools.map { result -> tuple(result.meta, result.contigs) }
                contig_taxonomy = blobtools.map { result -> tuple(result.meta, result.tax) }
                ch_multiqc_files = ch_multiqc_files.mix(blobtools.map { result -> result.mqc })
                ch_published = ch_published.mix(blobtools.map { result -> [destination: 'blob', files: [result.tax, result.contigs, result.tax_split]] })
            } else {
                bowtie2_remap = BOWTIE2_REMAP(ctg1000)
                remap_input = trimmed_reads.join(bowtie2_remap.map { result -> tuple(result.meta, result.index) })
                remap = REMAP(remap_input, BooleanParams.value(params, 'allow_multi_align'))
                ch_multiqc_remap = remap.map { result -> result.mqc_tsv }
                ch_published = ch_published.mix(remap.map { result -> [destination: 'remap', files: result] })
                ch_reblob_input = diamond_blastx
                    .map { result -> tuple(result.meta, result.contigs, result.nt, result.uniprot, result.has_uniprot) }
                    .join(remap.map { result -> tuple(result.meta, result.bam, result.bai) })
                reblobtools = REBLOBTOOLS(ch_reblob_input, blob_db)
                acdc_contigs = reblobtools.map { result -> tuple(result.meta, result.contigs) }
                contig_taxonomy = reblobtools.map { result -> tuple(result.meta, result.tax) }
                ch_multiqc_files = ch_multiqc_files.mix(reblobtools.map { result -> result.mqc })
                ch_published = ch_published.mix(reblobtools.map { result -> [destination: 'reblob', files: [result.tax, result.contigs, result.tax_split]] })
            }

            if (acdc_enabled) {
                acdc = ACDC(
                    acdc_contigs,
                    contig_taxonomy,
                    kraken1_db
                )
                ch_multiqc_files = ch_multiqc_files.mix(acdc.map { result -> result.mqc })
                ch_published = ch_published.mix(acdc.map { result -> [destination: 'acdc', files: [result.out_put]] })
            }

            if (sc_mode && ass && !pasa_enabled && BooleanParams.value(params, 'graphbin')) {
                graphbin_input = ctg1000.join(contig_taxonomy, failOnMismatch: true)
                    .map { meta, assembly, taxonomy -> tuple(meta, assembly, taxonomy, [], []) }
                seeds = GRAPHBIN_SEEDS(graphbin_input, params.split_bac_level, params.split_euk_level)
                graphbin = GRAPHBIN(
                    contig.collect { entry -> entry[1] },
                    contig_path.collect { entry -> entry[1] },
                    contig_graph.collect { entry -> entry[1] },
                    ctg1000.collect { entry -> entry[1] },
                    seeds.collect { result -> result.assignments }
                )
                ch_multiqc_files = ch_multiqc_files.mix(graphbin.map { result -> result.mqc })
                ch_published = ch_published.mix(graphbin.map { result -> [destination: 'graphbin', files: result] })
            }
        }
    }
    tsne = TSNE(ctg)
    ch_multiqc_files = ch_multiqc_files.mix(tsne.map { result -> result.mqc })
    ch_published = ch_published.mix(tsne.map { result -> [destination: 'tsne', files: [result.tsv]] })

    // PANGENOME ANALYSIS
    if (BooleanParams.value(params, 'pangenome')) {
        if (params.genusName && params.coreGenesFile) {
            ch_pangenome_input = ctg.map { meta, contigs ->
                tuple(meta, contigs, params.genusName, mgpg_db, coreGenesFile)
            }
            if (BooleanParams.value(params, 'completeness')) {
                completeness = COMPLETENESS(ch_pangenome_input)
                ch_multiqc_files = ch_multiqc_files.mix(completeness.map { result -> result.mqc })
                ch_published = ch_published.mix(completeness.map { result -> [destination: 'mgpg', files: [result.txt]] })
            }
            if (BooleanParams.value(params, 'tree')) {
                tree = TREE(ch_pangenome_input)
                ch_published = ch_published.mix(tree.map { result -> [destination: 'mgpg', files: result] })
            }
        }
    }

    kofam_enabled = BooleanParams.value(params, 'kofam') && params.kofam_profile && params.kofam_kolist
    prokka_for_split = channel.empty()
    kofam_for_split = channel.empty()
    if (taxbin_enabled && !annotation_options.pgap && annotation_options.fallback == 'prokka') {
        // Keep the assembly-level gene and KO assignments for TaxBin reports.
        assembly_prokka = PROKKA(ctg, annotation_options.proteins)
        prokka_for_split = assembly_prokka.map { result ->
            def directory = result.prokka_for_split
            tuple(result.meta, directory.resolve("${directory.name}.gff"))
        }
        if (kofam_enabled) {
            assembly_kofam = KOFAMSCAN_FOR_SPLIT(
                assembly_prokka.map { result -> tuple(result.meta, result.faa) },
                kofam_profile, kofam_kolist
            )
            kofam_for_split = assembly_kofam.map { result ->
                tuple(result.meta, result.txt.find { report -> report.name.endsWith('_KOs_mapper.txt') })
            }
        }
    }

    if (!euk) {
        uniop = UNIOP(prokaryotic_ctg)
        prompredict = PROMPREDICT(prokaryotic_ctg)
        ch_published = ch_published.mix(uniop.map { result -> [destination: 'operons', files: result] })
        ch_published = ch_published.mix(prompredict.map { result -> [destination: 'promoters', files: result] })
    }

    // STARAMR
    if (!BooleanParams.value(params, 'euk')) {
        if (BooleanParams.value(params, 'acquired') || BooleanParams.value(params, 'point')) {
            ch_staramr_input = prokaryotic_ctg.map { meta, contigs ->
                tuple(meta, contigs, BooleanParams.value(params, 'acquired'), BooleanParams.value(params, 'point'), params.pointfinder_species ?: '')
            }
            staramr = STARAMR(ch_staramr_input)
            ch_multiqc_files = ch_multiqc_files.mix(staramr.map { result -> result.mqc })
            ch_published = ch_published.mix(staramr.map { result -> [destination: 'ARG', files: [result.out_put]] })
        }
    }

    ch_multiqc_gtdb = channel.empty()
    final_genomes = mc_mode ? channel.empty() : prokaryotic_ctg
    mc_binning_inputs = channel.empty()
    if (taxbin_enabled) {
        TAXBIN(ctg1000, contig_taxonomy, prokka_for_split, kofam_for_split,
            params.split_bac_level, params.split_euk_level, eukcc_db)
        final_genomes = TAXBIN.out.genomes
        ch_multiqc_files = ch_multiqc_files.mix(TAXBIN.out.mqc)
        ch_published = ch_published.mix(TAXBIN.out.published)
        mc_binning_inputs = mc_binning_inputs.mix(
            TAXBIN.out.binning.map { meta, bins, _assignments -> tuple(meta, 'TaxBin', bins) }
        )
    }
    if (dcvbin_enabled) {
        dcvbin_contigs = FILTER_CONTIGS(ctg1000, 2000)
        dcvbin = DCVBIN(
            dcvbin_contigs.filter { result -> result.filtered.size() > 0 }
                .map { result -> tuple(result.meta, result.filtered) },
            channel.empty(),
            false
        )
        ch_multiqc_files = ch_multiqc_files.mix(dcvbin.mqc_tsv.map { _meta, tsv -> tsv })
        ch_published = ch_published.mix(dcvbin.published)
        mc_binning_inputs = mc_binning_inputs.mix(
            dcvbin.bins_dir.map { meta, bins -> tuple(meta, 'DCVBin', bins) }
        )
    }
    if (taxvamb_enabled) {
        METABULI_CONTIG_TAXONOMY(ctg1000, mc_binning.metabuli_db)
        taxvamb_input = ctg1000.join(METABULI_CONTIG_TAXONOMY.out.taxonomy, failOnMismatch: true)
            .map { meta, assembly, taxonomy -> tuple(meta, assembly, taxonomy) }
        taxvamb = TAXVAMB_SEQUENCE(taxvamb_input)
        ch_multiqc_files = ch_multiqc_files.mix(
            METABULI_CONTIG_TAXONOMY.out.mqc_tsv,
            taxvamb.map { result -> result.mqc_tsv }
        )
        ch_published = ch_published.mix(
            METABULI_CONTIG_TAXONOMY.out.published,
            taxvamb.map { result -> [destination: 'binning/taxvamb', files: [result.results]] }
        )
        mc_binning_inputs = mc_binning_inputs.mix(
            taxvamb.map { result -> tuple(result.meta, 'TaxVAMB', result.results) }
        )
    }

    if (quickbin_enabled) {
        quickbin = QUICKBIN(ctg1000)
        ch_multiqc_files = ch_multiqc_files.mix(quickbin.map { result -> result.mqc_tsv })
        ch_published = ch_published.mix(quickbin.map { result ->
            [destination: "binning/quickbin/${result.meta.id}", files: [result.bins, result.assignments, result.mqc_tsv]]
        })
        mc_binning_inputs = mc_binning_inputs.mix(
            quickbin.map { result -> tuple(result.meta, 'QuickBin', result.bins) }
        )
    }

    mc_das_enabled = false
    if (mc_mode) {
        mc_das_enabled = true
        mc_domain = MC_BIN_DOMAIN(
            mc_binning_inputs,
            file("${projectDir}/bin/classify_mc_bins.py", checkIfExists: true)
        )
        mc_grouped = mc_domain
            .map { result ->
                tuple(result.meta.id.toString(), result.meta, result.domain, result.euk_bins, result.prok_assignments)
            }
            .groupTuple(by: 0)
        mc_collect_input = mc_grouped.map { _id, metas, domains, euk_bins, prok_assignments ->
            tuple(metas[0], domains, euk_bins, prok_assignments)
        }
        mc_collected = MC_BIN_COLLECT(mc_collect_input)
        mc_skani = MC_SKANI_DEREP(
            mc_collected.map { result -> tuple(result.meta, result.euk_bins) },
            file("${projectDir}/bin/skani_dereplicate.py", checkIfExists: true)
        )
        mc_das_input = mc_collected
            .map { result ->
                tuple(result.meta.id.toString(), result.meta, result.prok_assignments)
            }
            .join(
                ctg1000.map { meta, assembly -> tuple(meta.id.toString(), assembly) },
                failOnMismatch: true
            )
            .map { _id, meta, prok_assignments, assembly -> tuple(meta, assembly, prok_assignments) }
        mc_das = MC_DAS_TOOL(mc_das_input)

        ch_multiqc_files = ch_multiqc_files.mix(
            mc_collected.map { result -> result.mqc },
            mc_skani.map { result -> result.mqc },
            mc_das.map { result -> result.mqc }
        )
        ch_published = ch_published.mix(
            mc_collected.map { result ->
                [destination: "binning/mc_domain/${result.meta.id}", files: [result.euk_bins, result.prok_assignments, result.domains]]
            },
            mc_skani.map { result ->
                [destination: "binning/mc_eukaryotic/${result.meta.id}", files: [result.representatives, result.clusters, result.skani]]
            },
            mc_das.map { result ->
                [destination: "binning/mc_das_tool/${result.meta.id}", artifact_id: 'consensus_bins', sample_id: result.meta.id, files: result.bins]
            }
        )
        final_genomes = mc_das
            .map { result -> tuple(result.meta, result.bins) }
            .flatMap { meta, bins ->
                file(bins).listFiles().findAll { entry -> entry.name.endsWith('.fa') }
                    .collect { genome_bin -> tuple(meta, genome_bin) }
            }
    }

    ch_annotation_taxa = channel.empty()
    if (gtdb_enabled && (mc_das_enabled || (!mc_mode && annotation_options.pgap && gtdb.isDirectory()))) {
        ch_final_fastas = final_genomes.map { _meta, genome_fasta -> genome_fasta }.toList()
            .filter { fastas -> !fastas.isEmpty() }.map { fastas -> fastas.toSet() }
        gtdbtk = GTDBTK(ch_final_fastas, gtdb)
        if (gtdb.isDirectory()) ch_annotation_taxa = gtdbtk.map { result -> result.taxa }
        ch_multiqc_gtdb = gtdbtk.map { result -> result.mqc_tsv }
        ch_published = ch_published.mix(gtdbtk.flatMap { result -> [
            [destination: 'gtdb', artifact_id: 'gtdbtk_results', files: result.out],
            [destination: 'gtdb', files: [result.taxa, result.mqc_tsv]]
        ] })
        if (bulk_abundance) {
            bulk_dominance = BULK_SPECIES_DOMINANCE(
                bulk_abundance,
                gtdbtk.map { result -> result.out },
                bulk_species_options.top_n,
                bulk_species_options.min_pct
            )
            ch_multiqc_files = ch_multiqc_files.mix(bulk_dominance.map { result -> result.mqc })
            ch_published = ch_published.mix(bulk_dominance.map { result -> [destination: 'bulk_dominance', files: result] })
        }
    }

    faa = channel.empty()
    ch_multiqc_prokka = channel.empty()
    if (euk || sag_auto_decontam) {
        if (gene_predictor == 'helixer') {
            helixer = HELIXER(
                eukaryotic_ctg,
                helixer_model,
                file("$baseDir/bin/gff_to_faa.py", checkIfExists: true)
            )
            ch_multiqc_files = ch_multiqc_files.mix(helixer.map { result -> result.mqc })
            ch_published = ch_published.mix(helixer.map { result -> [destination: 'helixer', files: [result.faa, result.gff, result.out_put]] })
            faa = helixer.map { result -> tuple(result.meta, result.faa) }
        } else if (gene_predictor == 'metaeuk') {
            metaeuk = METAEUK(eukaryotic_ctg, metaeuk_db)
            ch_multiqc_files = ch_multiqc_files.mix(metaeuk.map { result -> result.mqc })
            ch_published = ch_published.mix(metaeuk.map { result -> [destination: 'metaeuk', files: [result.faa, result.out_put]] })
            faa = metaeuk.map { result -> tuple(result.meta, result.faa) }
        } else {
            augustus = AUGUSTUS(eukaryotic_ctg)
            ch_multiqc_files = ch_multiqc_files.mix(augustus.map { result -> result.mqc })
            ch_published = ch_published.mix(augustus.map { result -> [destination: 'augustus', files: [result.faa, result.out_put]] })
            faa = augustus.map { result -> tuple(result.meta, result.faa) }
        }
        if (!mc_mode) {
            eukcc = EUKCC(eukaryotic_ctg, eukcc_db)
            ch_multiqc_files = ch_multiqc_files.mix(eukcc.map { result -> result.mqc })
            ch_published = ch_published.mix(eukcc.map { result -> [destination: 'eukcc', files: [result.out_put]] })
        }
    }
    if (analyse_assemblies && !euk && (!mc_mode || mc_das_enabled)) {
        ANNOTATE_PROKARYOTIC_GENOMES(final_genomes, ch_annotation_taxa.toList(), annotation_options)
        ch_published = ch_published.mix(ANNOTATE_PROKARYOTIC_GENOMES.out.published)
        faa = faa.mix(ANNOTATE_PROKARYOTIC_GENOMES.out.proteins)
        ch_multiqc_prokka = ANNOTATE_PROKARYOTIC_GENOMES.out.prokka_multiqc
        ch_multiqc_files = ch_multiqc_files.mix(ANNOTATE_PROKARYOTIC_GENOMES.out.annotation_mqc)
        phispy = PHISPY(ANNOTATE_PROKARYOTIC_GENOMES.out.genbank)
        ch_multiqc_files = ch_multiqc_files.mix(phispy.map { result -> result.mqc })
        ch_published = ch_published.mix(phispy.map { result -> [destination: 'prophages', files: [result.out_operon]] })
    }

    if (BooleanParams.value(params, 'eggnog') && params.eggnog_db) {
        eggnog = EGGNOG(faa, eggnog_db)
        ch_multiqc_eggnog = eggnog.map { result -> result.mqc_tsv }
        ch_published = ch_published.mix(eggnog.map { result -> [destination: 'eggnog', files: result] })
    }

    if (kofam_enabled) {
        kofamscan = KOFAMSCAN(faa, kofam_profile, kofam_kolist)
        ch_multiqc_kofam = kofamscan.map { result -> result.mqc_tsv }
        ch_published = ch_published.mix(kofamscan.map { result -> [destination: 'kofam', files: result] })
    }

    ch_multiqc_versions = channel.empty()
    software_versions = GET_SOFTWARE_VERSIONS(
        channel.topic('versions')
            .filter { version -> version instanceof Path }
            .mix(ch_vendor_versions)
            .map { version ->
                def lines = version.text.readLines()
                def first_content = lines.find { line -> line.trim() && line.trim() != 'END_VERSIONS' }
                def indentation = first_content ? first_content.length() - first_content.stripLeading().length() : 0
                lines
                    .findAll { line -> line.trim() != 'END_VERSIONS' }
                    .collect { line -> indentation > 0 && line.length() >= indentation ? line.substring(indentation) : line }
                    .join('\n') + '\n'
            }
            .unique()
            .collectFile(name: 'collated_versions.yml', newLine: true)
    )
    ch_multiqc_versions = software_versions.map { result -> result.mqc_yml }
    ch_published = ch_published.mix(software_versions.flatMap { result -> [
        [destination: 'pipeline_info', artifact_id: 'software_versions', files: result.yml],
        [destination: 'pipeline_info', files: result.mqc_yml]
    ] })

    // MODULE: MULTIQC
    workflow_summary = create_workflow_summary(summary)
    ch_workflow_summary = channel.value(workflow_summary)

    ch_multiqc_files = ch_multiqc_files.mix(ch_workflow_summary.collectFile(name: 'workflow_summary_mqc.yaml'))
    ch_multiqc_files = ch_multiqc_files.mix(ch_multiqc_fastqc.collect { entry -> entry[1] }.ifEmpty([]))
    ch_multiqc_files = ch_multiqc_files.mix(ch_multiqc_trim_log.collect { entry -> entry[1] }.ifEmpty([]))
    ch_multiqc_files = ch_multiqc_files.mix(ch_multiqc_trim_zip.collect { entry -> entry[1] }.ifEmpty([]))
    ch_multiqc_files = ch_multiqc_files.mix(ch_multiqc_bowtie2.collect().ifEmpty([]))
    ch_multiqc_files = ch_multiqc_files.mix(ch_multiqc_versions)
    ch_multiqc_files = ch_multiqc_files.mix(ch_multiqc_samtools.collect { entry -> entry[1] }.ifEmpty([]))
    ch_multiqc_files = ch_multiqc_files.mix(ch_multiqc_preseq.collect { entry -> entry[1] }.ifEmpty([]))
    ch_multiqc_files = ch_multiqc_files.mix(ch_multiqc_qualimap.collect { entry -> entry[1] }.ifEmpty([]))
    ch_multiqc_files = ch_multiqc_files.mix(ch_multiqc_checkm.collect().ifEmpty([]))
    ch_multiqc_files = ch_multiqc_files.mix(ch_multiqc_checkm2.collect().ifEmpty([]))
    ch_multiqc_files = ch_multiqc_files.mix(ch_multiqc_gtdb.collect().ifEmpty([]))
    ch_multiqc_files = ch_multiqc_files.mix(ch_multiqc_quast.collect().ifEmpty([]))
    ch_multiqc_files = ch_multiqc_files.mix(ch_multiqc_quast_spades.collect().ifEmpty([]))
    ch_multiqc_files = ch_multiqc_files.mix(ch_multiqc_spades.collect().ifEmpty([]))
    ch_multiqc_files = ch_multiqc_files.mix(ch_multiqc_prokka.collect().ifEmpty([]))
    ch_multiqc_files = ch_multiqc_files.mix(ch_multiqc_kraken.collect { entry -> entry[1] }.ifEmpty([]))
    ch_multiqc_files = ch_multiqc_files.mix(ch_multiqc_remap.collect().ifEmpty([]))
    ch_multiqc_files = ch_multiqc_files.mix(ch_multiqc_eggnog.collect().ifEmpty([]))
    ch_multiqc_files = ch_multiqc_files.mix(ch_multiqc_kofam.collect().ifEmpty([]))

    MULTIQC (
        ch_multiqc_files.collect(),
        ch_multiqc_config.toList(),
        ch_multiqc_custom_config.toList(),
        ch_multiqc_logo.toList()
    )
    ch_published = ch_published.mix(MULTIQC.out.report.map { result ->
        [destination: 'MultiQC', artifact_id: 'multiqc_report', files: result]
    })
    ch_published = ch_published.mix(MULTIQC.out.data.map { result -> [destination: 'MultiQC', files: result] })
    ch_published = ch_published.mix(MULTIQC.out.plots.map { result -> [destination: 'MultiQC', files: result] })
    ch_published = ch_published.mix(MULTIQC.out.versions.map { result -> [destination: 'MultiQC', files: result] })
    OUTPUT_DOCUMENTATION(ch_output_docs)

    emit:
    summary_params = channel.value(summary)
    multiqc_report = MULTIQC.out.report.toList()
    published = ch_published
}

def nfcoreHeader(){
    // Log colors ANSI codes
    def monochrome = BooleanParams.value(params, 'monochrome_logs')
    def c_reset = monochrome ? '' : "\033[0m";
    def c_dim = monochrome ? '' : "\033[2m";
    def c_black = monochrome ? '' : "\033[0;30m";
    def c_green = monochrome ? '' : "\033[0;32m";
    def c_yellow = monochrome ? '' : "\033[0;33m";
    def c_blue = monochrome ? '' : "\033[0;34m";
    def c_purple = monochrome ? '' : "\033[0;35m";
    def c_cyan = monochrome ? '' : "\033[0;36m";
    def c_white = monochrome ? '' : "\033[0;37m";

    return """    ${c_dim}----------------------------------------------------${c_reset}
                                            ${c_green},--.${c_black}/${c_green},-.${c_reset}
    ${c_blue}        ___     __   __   __   ___     ${c_green}/,-._.--~\'${c_reset}
    ${c_blue}  |\\ | |__  __ /  ` /  \\ |__) |__         ${c_yellow}}  {${c_reset}
    ${c_blue}  | \\| |       \\__, \\__/ |  \\ |___     ${c_green}\\`-._,-`-,${c_reset}
                                            ${c_green}`._,._,\'${c_reset}
    ${c_purple}  gongyh/nf-core-scgs v${workflow.manifest.version}${c_reset}
    ${c_dim}----------------------------------------------------${c_reset}
    """.stripIndent()
}
