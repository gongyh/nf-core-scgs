include { WHOKARYOTE } from '../../modules/local/whokaryote'
include { MDMCLEANER } from '../../modules/local/mdmcleaner'
include { FCSGX } from '../../modules/local/fcsgx'

workflow SAG_DECONTAMINATION {
    take:
    full_assemblies
    compact_assemblies
    mdmcleaner_enabled
    mdmcleaner_db
    fcs_gx_enabled
    fcs_gx_db
    fcs_gx_taxids
    is_pasa

    main:
    classification = WHOKARYOTE(full_assemblies)
    by_domain = full_assemblies.join(compact_assemblies)
        .join(classification.map { result -> tuple(result.meta, result.domain.text.trim()) })
        .branch { meta, full, compact, domain ->
            prokaryote: domain == 'prokaryote'
                return tuple(meta, full, compact)
            eukaryote: domain == 'eukaryote'
                return tuple(meta, full, compact)
            undetermined: true
                return tuple(meta, full, compact)
        }

    reports = classification.map { result -> [destination: "sag_domain/${result.meta.id}", files: result] }
    multiqc_tables = classification.map { result -> result.mqc }

    prokaryote_assemblies = by_domain.prokaryote
    if (mdmcleaner_enabled) {
        mdmcleaner_input = prokaryote_assemblies.map { meta, assembly, _compact ->
            if (!mdmcleaner_db) error "Prokaryotic SAG ${meta.id} requires --mdmcleaner_db"
            tuple(meta, assembly)
        }
        mdmcleaner = MDMCLEANER(mdmcleaner_input, mdmcleaner_db ?: file('/dev/null'), is_pasa)
        prokaryote_assemblies = mdmcleaner.map { result -> tuple(result.meta, result.cleaned_assembly, result.compact_assembly) }
        reports = reports.mix(mdmcleaner.map { result -> [destination: "mdmcleaner/${result.meta.id}", files: result] })
        multiqc_tables = multiqc_tables.mix(mdmcleaner.map { result -> result.mqc })
    }

    eukaryote_assemblies = by_domain.eukaryote
    if (fcs_gx_enabled) {
        gx_input = eukaryote_assemblies.map { meta, assembly, _compact ->
            def taxid = fcs_gx_taxids[meta.id.toString()]
            if (!fcs_gx_db || !taxid) {
                error "Eukaryotic SAG ${meta.id} requires --fcs_gx_db and a target TaxID in --fcs_gx_taxids"
            }
            tuple(meta, assembly, taxid)
        }
        fcsgx = FCSGX(gx_input, fcs_gx_db ?: file('/dev/null'), is_pasa)
        eukaryote_assemblies = fcsgx.map { result -> tuple(result.meta, result.cleaned_assembly, result.compact_assembly) }
        reports = reports.mix(fcsgx.map { result -> [destination: "fcs_gx/${result.meta.id}", files: result] })
        multiqc_tables = multiqc_tables.mix(fcsgx.map { result -> result.mqc })
    }

    final_assemblies = prokaryote_assemblies.mix(eukaryote_assemblies, by_domain.undetermined)

    emit:
    full = final_assemblies.map { meta, assembly, _compact -> tuple(meta, assembly) }
    compact = final_assemblies.map { meta, _full, assembly -> tuple(meta, assembly) }
    prokaryotes = prokaryote_assemblies.map { meta, _full, assembly -> tuple(meta, assembly) }
    eukaryotes = eukaryote_assemblies.map { meta, _full, assembly -> tuple(meta, assembly) }
    published = reports
    mqc = multiqc_tables
}
