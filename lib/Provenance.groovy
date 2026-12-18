import groovy.json.JsonOutput
import java.nio.file.Path

/** Capture launch metadata and finalize after Nextflow's trace and provenance observers. */
class Provenance {
    private static final Map samples = Collections.synchronizedMap([:])
    private static boolean active = false

    static void start(def workflow, Map params, def log) {
        if (workflow.preview || workflow.outputDir.toUri().scheme != 'file') return
        samples.clear()
        active = true
        def metadata = metadata(workflow, params)
        runCollector('start', workflow.projectDir, workflow.outputDir, metadata, log)
    }

    static void recordSample(String sample, List paths) {
        if (active) samples[sample] = paths.collect { it.toUri().toString() }
    }

    static void finish(def workflow, Map params, def log) {
        if (workflow.preview || workflow.outputDir.toUri().scheme != 'file') return
        def metadata = metadata(workflow, params) + [
            state: workflow.success ? 'succeeded' : 'failed',
            finished_at: workflow.complete?.toString(),
            exit_code: workflow.exitStatus,
            error: workflow.errorMessage,
            sample_inputs: new LinkedHashMap(samples)
        ]
        def project = workflow.projectDir
        def output = workflow.outputDir
        // onComplete precedes trace, publication and nf-prov observer finalization.
        Runtime.runtime.addShutdownHook(new Thread({
            runCollector('finish', project, output, metadata, log)
        } as Runnable, 'scgs-provenance'))
    }

    private static Map metadata(def workflow, Map params) {
        def entrypoint = params.prepare_databases.toString().toBoolean() ? 'prepare_databases' :
            params.minimeta.toString().toBoolean() ? 'minimeta' : "scgs.${params.mode ?: 'sc'}"
        return [entrypoint: entrypoint.toString(), parameters: new LinkedHashMap(params),
            pipeline_version: workflow.manifest.version?.toString(), revision: workflow.commitId,
            nextflow_version: workflow.nextflow.version.toString(), session_id: workflow.sessionId.toString(),
            run_id: workflow.sessionId.toString(), run_name: workflow.runName, command: workflow.commandLine,
            profile: workflow.profile, container_engine: workflow.containerEngine, launch_dir: workflow.launchDir.toString(),
            project_dir: workflow.projectDir.toString(), started_at: workflow.start.toString(), stub: workflow.stubRun,
            resumed: workflow.resume, config_files: workflow.configFiles.collect { it.toString() }]
    }

    private static void runCollector(String phase, Path project, Path output, Map metadata, def log) {
        try {
            def process = new ProcessBuilder('python3', project.resolve('bin/scgs_provenance.py').toString(),
                phase, output.toString()).redirectError(ProcessBuilder.Redirect.INHERIT).redirectOutput(ProcessBuilder.Redirect.INHERIT).start()
            process.outputStream.withWriter('UTF-8') { writer -> writer.write(JsonOutput.toJson(metadata)) }
            if (process.waitFor() != 0) log.warn("SCGS provenance ${phase} failed; inspect the launch log")
        } catch (Exception error) {
            log.warn("SCGS provenance ${phase} failed: ${error.message}")
        }
    }
}
