module SimpleLogging

include("logging.jl") # logging

export  init_logger
export  set_level
export  @log_info
export  @log_warn
export  @log_debug
export  @log_trace
export  @log_notice
export  @log_error
export  @log_critical
export  @log_alert
export  @log_emergency


end # module
