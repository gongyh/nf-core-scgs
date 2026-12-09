class ScgsMode {
    static String resolve(Map params) {
        def mode = params.get('mode')
        if (mode != null && !(mode in ['bulk', 'sc', 'mc'])) {
            throw new IllegalArgumentException("--mode must be bulk, sc, or mc (got: ${mode})")
        }

        def mc = BooleanParams.value(params, 'mc')
        if (mc && mode != null && mode != 'mc') {
            throw new IllegalArgumentException('Conflicting SCGS modes. Select one of bulk, sc, or mc with --mode.')
        }

        if (mc) return 'mc'
        return mode ?: 'sc'
    }
}
