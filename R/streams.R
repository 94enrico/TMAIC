# Each configuration has its own stream. Each replication consumes one
# substream per role. Skipping an ID advances the state without simulating it.
.sim_rng_cache <- new.env(parent = emptyenv())

sim_rng_states <- function(n,replication_id,seed,roles) {
  if(!is.character(roles)||!length(roles)||anyNA(roles)||anyDuplicated(roles))
    stop("Supply distinct, ordered RNG roles.")
  role_count<-length(roles)
  key<-paste(seed,n,role_count,sep=":")
  if(!exists(key,envir=.sim_rng_cache,inherits=FALSE)) {
    set.seed(seed,kind="L'Ecuyer-CMRG",normal.kind="Inversion",sample.kind="Rejection")
    state<-get(".Random.seed",envir=.GlobalEnv)
    for(i in seq_len(n))state<-parallel::nextRNGStream(state)
    cache<-new.env(parent=emptyenv())
    cache$states<-new.env(hash=TRUE,parent=emptyenv())
    assign("1",state,envir=cache$states)
    cache$last_id<-1L;cache$last_state<-state
    assign(key,cache,envir=.sim_rng_cache)
  }
  cache<-get(key,envir=.sim_rng_cache,inherits=FALSE)
  while(cache$last_id<replication_id) {
    state<-cache$last_state
    for(i in seq_len(role_count))state<-parallel::nextRNGSubStream(state)
    cache$last_id<-cache$last_id+1L;cache$last_state<-state
    assign(as.character(cache$last_id),state,envir=cache$states)
  }
  state<-get(as.character(replication_id),envir=cache$states,inherits=FALSE)
  states<-vector("list",role_count)
  for(j in seq_len(role_count)) {
    states[[j]]<-state
    state<-parallel::nextRNGSubStream(state)
  }
  if(replication_id==cache$last_id && replication_id<.Machine$integer.max) {
    cache$last_id<-replication_id+1L;cache$last_state<-state
    assign(as.character(cache$last_id),state,envir=cache$states)
  }
  names(states)<-roles
  states
}
