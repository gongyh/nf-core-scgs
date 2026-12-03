class FcsAdaptorParams {
    static Map resolve(Map params, String defaultMode) {
        def mode = params.fcs_adaptor_mode == null ? defaultMode : params.fcs_adaptor_mode.toString()
        if (!(mode in ['prok', 'euk'])) {
            throw new IllegalArgumentException('--fcs_adaptor_mode must be prok or euk')
        }
        def minimum = params.fcs_adaptor_min_length.toString()
        if (!minimum.isInteger() || minimum.toInteger() < 1) {
            throw new IllegalArgumentException('--fcs_adaptor_min_length must be a positive integer')
        }
        return [mode: mode, min_length: minimum.toInteger()]
    }
}
