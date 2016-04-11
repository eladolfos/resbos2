void* write_log(void* log_info) {
    log* l = (log*) log_info; 
    log.log << log.message;

    return;
}
