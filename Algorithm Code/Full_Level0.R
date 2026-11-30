#!/usr/bin/env Rscript
library(igraph)
library(parallel)

######------            LOAD FUNCTIONS            ------######
# Deterministic expected-branching variant:
# - no Monte Carlo environment sampling in planning
# - exact blocked/clear expectation for H attempted moves
# - -log(1-p) deterministic base and terminal policy
# - fixed level-based predictions of other agents during each expectation tree

###---SET 1 UNCERTAINTY UPDATE---###
Env_update_1 <- function(alpha_0, beta_0, alpha_1, beta_1, l_v, y_v){
  # INPUT 
  # alpha_0, beta_0: parameters of Beta distribution (Z_v=0)
  # alpha_1, beta_1: parameters of Beta distribution (Z_v=1)
  # l_v: previous posterior log-odds of Z_v=1 (vector)
  # y_v: sensor observation (vector)
  
  # update log-odds
  theta_1 <- alpha_1/(alpha_1+beta_1)
  theta_0 <- alpha_0/(alpha_0+beta_0) # numerically same as predictive distribution
  
  # vectorized log-odds update
  l_v_pos <- ifelse(y_v == 1,
                    l_v + log(theta_1/theta_0),
                    l_v + log((1-theta_1)/(1-theta_0)))
  #if(y_v==1){
  #  l_v_pos <- l_v + log(theta_1/theta_0)
  #} else{
  #  l_v_pos <- l_v + log((1-theta_1)/(1-theta_0))
  #}
  p_v_pos <- exp(l_v_pos)/(1+exp(l_v_pos))
  
  # OUTPUT
  output <- list(logodds = l_v_pos,
                 prob = p_v_pos)
  
  return(output)
}

Env_update_2 <- function(alpha_0, beta_0, alpha_1, beta_1, y_vec, p_vec){
  # INPUT 
  # alpha_0, beta_0: parameters of Beta distribution (Z_v=0)
  # alpha_1, beta_1: parameters of Beta distribution (Z_v=1)
  # y_vec: sensor observation for all vertices in N_t
  # p_vec: posterior probability for all vertices in N_t
  
  # update sensor parameters
  alpha_1_pos <- alpha_1 + sum(p_vec*y_vec)
  beta_1_pos <- beta_1 + sum(p_vec*(1-y_vec))
  
  alpha_0_pos <- alpha_0 + sum((1-p_vec)*y_vec)
  beta_0_pos <- beta_0 + sum((1-p_vec)*(1-y_vec))
  
  # OUTPUT
  output <- list(alpha_0 = alpha_0_pos, beta_0 = beta_0_pos,
                 alpha_1 = alpha_1_pos, beta_1 = beta_1_pos)
  return(output)
}

### !!! Unused Function after Code Updating ###
sync_task_global <- function(task_global_df){
  # INPUT:
  # task_global_df: a dataframe with columns corresponding to agents, indicating remaining task
  
  task_global <- do.call(pmin, as.list(task_global_df))
  
  return(task_global)
}

Agent_update <- function(loc_i, index_i, agent_df, 
                         other_agent_pred, other_agent_actual,
                         nei_range, vertex_df, task_global){
  # INPUT:
  # loc_i: agent i current location at time t
  # index_i: agent i's index in the order
  # agent_df: all other agents' information at time t-1 with columns
  # index
  # type
  # location (private belief at prior time point)
  # other_agent_pred: the predicted location of other agents
  # other_agent_actual: the actual location of other agents
  # nei_range: distance to find sensor/communication range
  # vertex_df: dataframe vertex information with columns
  # x-coor
  # y-coor
  # prob
  # status_true
  # task_true (it should be the same for all agents,i.e., if some tasks have been completed, should be updated,
  # so when next agent sees this tasks, he/she knows there is no task left)
  # task
  # task_global: groundtruth remaining tasks
  
  # Step 1 - idenfity vertices in the range
  loc_i_coords <- as.numeric(vertex_df[loc_i, c("x.coor", "y.coor")])  # look up coordinates
  distances <- sqrt(rowSums((vertex_df[,c("x.coor","y.coor")] - matrix(loc_i_coords, nrow = nrow(vertex_df), 
                                                                       ncol = 2, byrow = TRUE))^2))
  row_index <- which(distances <= nei_range)
  
  # Step 2 - update vertices information (task info)
  vertex_df$task_true <- task_global
  if(length(row_index)>0){
    vertex_df$task[row_index] <- vertex_df$task_true[row_index] # task information
  }
  
  # Step 3 - idenfity agents order
  row_index <- which(agent_df$index < index_i)
  
  # Step 4 - update agent information
  # Step 4.1 behavior type
  agent_df$type <- 0
  #agent_df$type[row_index] <- 0
  # step 4.2 location
  distances <- sqrt(rowSums((vertex_df[other_agent_actual, c("x.coor","y.coor")] - matrix(loc_i_coords, nrow = nrow(agent_df), 
                                                                                          ncol = 2, byrow = TRUE))^2))
  actual_index <- which(distances <= nei_range)
  agent_df$location <- other_agent_pred
  agent_df$location[actual_index] <- other_agent_actual[actual_index]
  
  # OUTPUT
  output <- list(vertex_df=vertex_df,
                 agent_df=agent_df)
  return(output)
}

###---SET 2 MAJOR FUNCTIONS---###
Alg_OneStep <- function(graph_i, vertex_df,task_global,
                        alpha_0, beta_0, alpha_1, beta_1, theta_0_true, theta_1_true, nei_range,
                        loc_i, path_i, agent_df, lambda_1, lambda_2,
                        lambda_risk, H, K, cl_inner){
  # INPUT
  ### 1 - GRAPH INFO 
  # graph: igraph object 
  # vertex_df: dataframe vertex information with columns 
  # x-coor
  # y-coor
  # prob
  # status_true
  # task_true (it should be the same for all agents,i.e., if some tasks have been completed, should be updated,
  # so when next agent sees this tasks, he/she knows there is no task left)
  # task
  # task_global: the vector contains most up-to-date global task status.
  ### 2 - SENSOR INFO 
  # alpha_0, beta_0: parameters of Beta distribution (Z_v=0)
  # alpha_1, beta_1: parameters of Beta distribution (Z_v=1)
  # theta_0_true (Z*_v=1), theta_1_true (Z*_v=0): actual parameters to get sensor reading
  # nei_range: communication/sensor range
  ### 3 - AGENT INFO
  # loc_i: agent i current location
  # path_i: cumulative path for agent i
  # agent_df: all other agents' information at time t-1 with columns
  # index
  # type
  # location 
  # lambda_1, lambda_2: penalty weights for blockage/agent conflict
  ### 4 - SIMULATION SETTING
  # lambda_risk: weight on -log(1-p) in the deterministic base policy
  # H: length of simulated path
  # K: top number of tasks to be considered for each j
  
  
  # STEP 1 - initialization
  loc_current <- loc_i
  
  confirmed_blocked <- which(vertex_df$prob == 1)
  graph_current <- graph_i
  if(length(confirmed_blocked) > 0){
    edges_to_remove <- unique(unlist(lapply(confirmed_blocked, function(v){
      as.numeric(incident(graph_current, v, mode = "all"))
    })))
    if(length(edges_to_remove) > 0){
      graph_current <- delete_edges(graph_current, edges_to_remove)
    }
  }
  
  vertex_info_current <- vertex_df
  agent_info_current <- agent_df
  alpha_0_current <- alpha_0; alpha_1_current <- alpha_1
  beta_0_current <- beta_0; beta_1_current <- beta_1
  path_record <- path_i
  cost_edge <- 0
  cost_conflict_blockage <- 0
  #cost_conflict_agent <- 0 # need to run externally after all agents move
  
  # STEP 2 - make decision based on current information
  # STEP 2.1 - predict other agents' deterministic H-paths
  # loop over agents
  # (we maintain top K candidates for each j and store using list)
  # --- build optimistic graph (shared across all agents) ---
  Z_v_optimistic <- ifelse(vertex_info_current$prob > 0.99, 1, 0)
  graph_optimistic <- graph_update(graph_current, Z_v_optimistic)
  
  # --- identify incomplete tasks from i's perspective
  task_vec <- vertex_info_current$task
  uncomplete_index <- which(task_vec==1)
  
  # --- combine all agent locations: other agents + agent i
  all_agent_loc <- c(agent_info_current$location, loc_i)
  n_all <- length(all_agent_loc)
  top1_task_all <- rep(NA, n_all)
  
  if(length(uncomplete_index)==0){
    # no task left
    output <- list(graph = graph_current,
                   next_vertex = loc_current,
                   path = path_record,
                   cost_edge = cost_edge,
                   cost_conflict_blockage = cost_conflict_blockage,
                   vertex_df = vertex_info_current,
                   alpha_0 = alpha_0_current, beta_0 = beta_0_current,
                   alpha_1 = alpha_1_current, beta_1 = beta_1_current,
                   agent_j_next = agent_info_current$location)
    return(output)
  }
  
  if (length(uncomplete_index)>0){
    # distances: rows = source agents, cols = incomplete task
    dist_mat <- distances(
      graph_optimistic,
      v    = all_agent_loc,
      to   = uncomplete_index,
      weights = E(graph_optimistic)$cost,
      mode = "all"
    )
    for(a in seq_len(n_all)){
      d_row <- dist_mat[a,]
      if(any(is.finite(d_row))){
        
        min_dist  <- min(d_row[is.finite(d_row)])
        tied_cols <- which(d_row == min_dist)
        if(length(tied_cols) > 1){
          tied_tasks <- uncomplete_index[tied_cols]
          adjusted_weights <- risk_adjusted_edge_weights(
            graph_optimistic,
            vertex_info_current$prob
          )
          adjusted_dist <- distances(
            graph_optimistic,
            v       = all_agent_loc[a],
            to      = tied_tasks,
            weights = adjusted_weights,
            mode    = "all"
          )
          dist_mat[a, tied_cols] <- as.numeric(adjusted_dist)
        }
        
        best_col <- which.min(dist_mat[a, ])
        top1_task_all[a] <- uncomplete_index[best_col]
      }
    }
  }
  top1_task_i <- top1_task_all[n_all]
  # --- predict other agents' deterministic H paths ---
  agent_j_next <- rep(NA, nrow(agent_info_current))
  # export variables needed by inner workers
  clusterExport(cl_inner, varlist = c(
    "graph_current", "vertex_info_current",
    "all_agent_loc", "top1_task_all",
    "dist_mat", "uncomplete_index",
    "agent_info_current",
    "H", "K",
    "lambda_1", "lambda_2", "lambda_risk"
  ), envir = environment())
  #agent_j_path <- list()
  agent_j_path <- parLapply(cl_inner, seq_len(nrow(agent_info_current)), function(agent_index){
    loc_j <- agent_info_current$location[agent_index]
    
    # no tasks left
    if(length(uncomplete_index) == 0) return(list())
    
    # compute shortest distances from loc_j to incomplete tasks
    opt_distances   <- as.numeric(dist_mat[agent_index, ])
    reachable_index <- which(is.finite(opt_distances))
    if(length(reachable_index) == 0) return(list())
    
    # select top K tasks
    ranked          <- reachable_index[order(opt_distances[reachable_index])]
    top_tasks_index <- ranked[1:min(K, length(ranked))]
    top_tasks       <- uncomplete_index[top_tasks_index]
    top_distances   <- opt_distances[top_tasks_index]
    top_probs       <- exp(-top_distances) / sum(exp(-top_distances))
    
    # Generate one deterministic H-path for each top-K task hypothesis.
    result <- list()
    if(agent_info_current$type[agent_index] == 1){
      for(k in seq_along(top_tasks)){
        path_result <- H_Path_1(graph_i    = graph_current,
                                loc_j      = loc_j,
                                loc_other  = all_agent_loc[-agent_index],
                                task_ij    = top_tasks[k],
                                task_other = top1_task_all[-agent_index],
                                p_v_pos    = vertex_info_current$prob,
                                H          = H,
                                lambda_1   = lambda_1,
                                lambda_2   = lambda_2,
                                lambda_risk = lambda_risk)
        result[[k]] <- path_result$vertices
        names(result)[k] <- as.character(round(top_probs[k], 4))
      }
    } else {
      for(k in seq_along(top_tasks)){
        path_result <- H_Path_0(graph_i  = graph_current,
                                loc_j    = loc_j,
                                task_ij  = top_tasks[k],
                                p_v_pos  = vertex_info_current$prob,
                                H        = H,
                                lambda_1 = lambda_1,
                                lambda_risk = lambda_risk)
        result[[k]] <- path_result$vertices
        names(result)[k] <- as.character(round(top_probs[k], 4))
      }
    }
    return(result)
  })
  
  # --- extract most likely next location for each agent j ---
  for(agent_index in seq_len(nrow(agent_info_current))){
    loc_j <- agent_info_current$location[agent_index]
    
    if(length(agent_j_path[[agent_index]]) == 0){
      agent_j_next[agent_index] <- loc_j
      next
    }
    
    top_probs     <- as.numeric(names(agent_j_path[[agent_index]]))
    next_vertices <- sapply(seq_along(agent_j_path[[agent_index]]), function(k){
      possible_path <- agent_j_path[[agent_index]][[k]]
      if(length(possible_path) >= 2) possible_path[2] else loc_j
    })
    
    prob_by_vertex         <- tapply(top_probs, next_vertices, sum)
    agent_j_next[agent_index] <- as.integer(names(which.max(prob_by_vertex)))
  }
  
  # STEP 2.2 - exact expected H-step branching plus deterministic tail
  # distance computation
  if(is.na(top1_task_i)){
    warning("Agent i has no reachable tasks under optimistic graph.")
    output <- list(graph = graph_current,
                   next_vertex = loc_current,
                   path = path_record,
                   cost_edge = cost_edge,
                   cost_conflict_blockage = cost_conflict_blockage,
                   vertex_df = vertex_info_current,
                   alpha_0 = alpha_0_current, beta_0 = beta_0_current,
                   alpha_1 = alpha_1_current, beta_1 = beta_1_current,
                   agent_j_next = agent_j_next)
    return(output)
  }
  # run H-step rollout for agent i
  agent_i_output <- H_path_cost (graph_i = graph_current, 
                                 loc_i = loc_current, 
                                 path_i = path_record,
                                 agent_j_path,
                                 agent_j_start = agent_info_current$location,
                                 task_i = top1_task_i, 
                                 p_v_pos = vertex_info_current$prob,
                                 H = H, 
                                 lambda_1 = lambda_1, 
                                 lambda_2 = lambda_2,
                                 task_vec,
                                 lambda_risk = lambda_risk)
  best_edge <- agent_i_output$best_edge
  best_next_vertex <- agent_i_output$best_next_vertex
  
  # STEP 2.3 - move to new location and calculate cost (edge/blockage/agent conflict)
  true_blockage <- (vertex_info_current$status_true[best_next_vertex]==1)
  if(true_blockage){
    # blocked - penalty, agent stays
    cost_conflict_blockage <- cost_conflict_blockage + lambda_1
    loc_current <- loc_current
    vertex_info_current$prob[best_next_vertex] <- 1
    # update igraph
    Z_v_update <- ifelse(vertex_info_current$prob == 1, 1, 0)
    graph_current <- graph_update(graph_current, Z_v_update)
    
  } else{
    # clear and move
    cost_edge <- cost_edge +  E(graph_current)[best_edge]$cost
    loc_current <- best_next_vertex
    vertex_info_current$prob[best_next_vertex] <- 0
  }
  path_record <- c(path_record, loc_current)
  # check if task complete
  if(task_global[loc_current] == 1){
    vertex_info_current$task[loc_current] <- 0
    vertex_info_current$task_true[loc_current] <- 0
    task_global[loc_current] <- 0
  }
  
  
  # STEP 3 - update environment information
  # STEP 3.1 - collect sensor reading
  # identify vertices within sensing range of current location
  distances_to_vertices <- sqrt(
    rowSums(
      (vertex_info_current[, c("x.coor", "y.coor")] -
         matrix(as.numeric(vertex_info_current[loc_current, c("x.coor", "y.coor")]),
                nrow = nrow(vertex_info_current), ncol = 2, byrow = TRUE))^2
    )
  )
  in_range_index <- which(distances_to_vertices <= nei_range)
  
  # exclude vertices already confirmed (prob == 0 or prob == 1)
  unconfirmed_index <- in_range_index[
    vertex_info_current$prob[in_range_index]>0 &
      vertex_info_current$prob[in_range_index]<1
  ]
  
  # generate sensor observations using true sensor parameters
  # we consider all vertices (including observed ones for sensor update)
  true_status_in_range <- vertex_info_current$status_true[in_range_index]
  prob_obs <- ifelse(true_status_in_range == 1, theta_1_true, theta_0_true)
  y_obs <- rbinom(n = length(in_range_index), size = 1, prob = prob_obs)
  
  unconfirmed_pos <- which(in_range_index %in% unconfirmed_index)
  y_obs_unconfirmed <- y_obs[unconfirmed_pos]
  
  # STEP 3.2 - update environmental uncertainty
  if (length(unconfirmed_index)>0){
    l_v_vec <- log(vertex_info_current$prob[unconfirmed_index]/
                     (1-vertex_info_current$prob[unconfirmed_index]))
    
    
    out_env_pos <- Env_update_1(alpha_0 = alpha_0_current,
                                beta_0  = beta_0_current,
                                alpha_1 = alpha_1_current,
                                beta_1  = beta_1_current,
                                l_v     = l_v_vec,
                                y_v     = y_obs_unconfirmed)
    
    vertex_info_current$prob[unconfirmed_index] <- out_env_pos$prob
  }
  
  # task update
  vertex_info_current$task[in_range_index] <- vertex_info_current$task_true[in_range_index]
  
  # STEP 3.3 - update sensor uncertainty
  if(length(in_range_index) > 0){
    out_sensor <- Env_update_2(alpha_0 = alpha_0_current,
                               beta_0  = beta_0_current,
                               alpha_1 = alpha_1_current,
                               beta_1  = beta_1_current,
                               y_vec   = y_obs,
                               p_vec   = vertex_info_current$prob[in_range_index])
    alpha_0_current <- out_sensor$alpha_0
    beta_0_current  <- out_sensor$beta_0
    alpha_1_current <- out_sensor$alpha_1
    beta_1_current  <- out_sensor$beta_1
  }
  
  # The following should be updated externally.....
  # STEP 3.3 - move all other agents to location based on belief
  
  # STEP 3.4 - update agent uncertainty
  
  
  # OUTPUT
  output <- list(graph = graph_current,
                 next_vertex = loc_current,
                 path = path_record,
                 cost_edge = cost_edge,
                 cost_conflict_blockage = cost_conflict_blockage,
                 vertex_df = vertex_info_current,
                 alpha_0 = alpha_0_current, beta_0 = beta_0_current,
                 alpha_1 = alpha_1_current, beta_1 = beta_1_current,
                 task_global = task_global,
                 agent_j_next = agent_j_next)
  
  return(output)
}

Alg_agent_conflict <- function(path_df, lambda_2){
  # INPUT:
  # path_df: a dataframe with columns representing agent's path record
  # lambda_2: penalty for agent conflict 
  # type 1: move to the same vertex
  # type 2: travel along the same edge (opposite direction)
  n_steps <- nrow(path_df)
  
  prev_loc <- as.numeric(path_df[n_steps-1, ])
  curr_loc  <- as.numeric(path_df[n_steps, ])
  
  # type 1: same destination - outer equality matrix, count upper triangle
  type1_matrix <- outer(curr_loc, curr_loc, "==")
  
  # type 2: swap - agent i prev==agent j curr AND agent i curr==agent j prev
  type2_matrix <- outer(prev_loc, curr_loc, "==") & outer(curr_loc, prev_loc, "==")
  
  # combine: either conflict type, upper triangle only (unique pairs)
  conflict_matrix <- (type1_matrix | type2_matrix)
  n_conflicts <- sum(conflict_matrix[upper.tri(conflict_matrix)])
  
  total_penalty <- n_conflicts * lambda_2
  
  return(total_penalty)
}

###---SET 3 TEAM EFFORT---###
logrisk_vertex_cost <- function(p_v_pos, epsilon = 1e-10){
  -log(pmax(1 - pmin(pmax(p_v_pos, 0), 1), epsilon))
}

logrisk_edge_weights <- function(graph_i, p_v_pos, lambda_risk = 1,
                                 epsilon = 1e-10){
  edges <- as_edgelist(graph_i, names = FALSE)
  base_cost <- E(graph_i)$cost
  vertex_risk <- logrisk_vertex_cost(p_v_pos, epsilon)
  edge_risk <- rowMeans(cbind(
    vertex_risk[edges[, 1]],
    vertex_risk[edges[, 2]]
  ))
  base_cost + lambda_risk * edge_risk
}

predicted_conflict_cost <- function(from, to, time_index,
                                    other_paths, lambda_2){
  if(length(other_paths) == 0) return(0)
  
  n_conflicts <- 0
  for(path_j in other_paths){
    if(is.null(path_j) || length(path_j) == 0) next
    prev_index <- min(time_index, length(path_j))
    next_index <- min(time_index + 1, length(path_j))
    other_from <- path_j[prev_index]
    other_to <- path_j[next_index]
    
    vertex_conflict <- other_to == to
    edge_swap <- from != to &&
      other_from == to &&
      other_to == from
    if(vertex_conflict || edge_swap){
      n_conflicts <- n_conflicts + 1
    }
  }
  
  n_conflicts * lambda_2
}

choose_logrisk_action <- function(graph_i, loc_i, task_i, p_v_pos,
                                  lambda_risk, other_paths = list(),
                                  time_index = 1, lambda_2 = 0,
                                  infeasible = 40){
  if(loc_i == task_i){
    return(list(edge = NA_integer_, next_vertex = loc_i, score = 0))
  }
  
  Z_blocked <- ifelse(p_v_pos > 0.99, 1, 0)
  graph_belief <- graph_update(graph_i, Z_blocked)
  D <- as.numeric(incident(graph_belief, loc_i, mode = "all"))
  if(length(D) == 0) return(NULL)
  
  endpoints <- ends(graph_belief, D, names = FALSE)
  next_vertices <- ifelse(
    endpoints[, 1] == loc_i,
    endpoints[, 2],
    endpoints[, 1]
  )
  feasible <- p_v_pos[next_vertices] <= 0.99 &
    is.finite(E(graph_belief)[D]$cost)
  D <- D[feasible]
  next_vertices <- next_vertices[feasible]
  if(length(D) == 0) return(NULL)
  
  weights <- logrisk_edge_weights(
    graph_belief,
    p_v_pos,
    lambda_risk
  )
  remaining <- as.numeric(distances(
    graph_belief,
    v = next_vertices,
    to = task_i,
    weights = weights,
    mode = "all"
  ))
  
  scores <- rep(Inf, length(D))
  for(d in seq_along(D)){
    if(next_vertices[d] == task_i){
      remaining_d <- 0
    } else {
      remaining_d <- remaining[d]
    }
    if(!is.finite(remaining_d)) next
    
    scores[d] <- weights[D[d]] + remaining_d +
      predicted_conflict_cost(
        from = loc_i,
        to = next_vertices[d],
        time_index = time_index,
        other_paths = other_paths,
        lambda_2 = lambda_2
      )
  }
  
  if(all(!is.finite(scores))) return(NULL)
  winner <- which.min(scores)
  list(
    edge = D[winner],
    next_vertex = next_vertices[winner],
    score = scores[winner]
  )
}

deterministic_H_path <- function(graph_i, loc_i, task_i, p_v_pos,
                                 H, lambda_risk,
                                 other_paths = list(), lambda_2 = 0,
                                 infeasible = 40){
  path_vertices <- rep(as.integer(loc_i), H + 1)
  path_edges <- rep(0L, H)
  loc_current <- as.integer(loc_i)
  p_current <- p_v_pos
  steps_used <- 0L
  
  if(is.na(task_i)){
    attr(path_vertices, "steps_used") <- steps_used
    return(list(vertices = path_vertices, edges = path_edges))
  }
  
  for(h in seq_len(H)){
    if(loc_current == task_i) break
    
    action <- choose_logrisk_action(
      graph_i = graph_i,
      loc_i = loc_current,
      task_i = task_i,
      p_v_pos = p_current,
      lambda_risk = lambda_risk,
      other_paths = other_paths,
      time_index = h,
      lambda_2 = lambda_2,
      infeasible = infeasible
    )
    if(is.null(action)) break
    
    path_edges[h] <- action$edge
    loc_current <- action$next_vertex
    p_current[loc_current] <- 0
    path_vertices[h + 1] <- loc_current
    if(h < H) path_vertices[(h + 2):(H + 1)] <- loc_current
    steps_used <- h
  }
  
  attr(path_vertices, "steps_used") <- steps_used
  list(vertices = path_vertices, edges = path_edges)
}

prediction_scenarios <- function(agent_j_path, agent_j_start, H){
  n_other <- length(agent_j_start)
  if(n_other == 0){
    return(list(list(paths = list(), probability = 1)))
  }
  
  choices <- vector("list", n_other)
  choice_probs <- vector("list", n_other)
  for(j in seq_len(n_other)){
    paths_j <- agent_j_path[[j]]
    if(length(paths_j) == 0){
      stay_path <- rep(as.integer(agent_j_start[j]), H + 1)
      attr(stay_path, "steps_used") <- 0L
      choices[[j]] <- list(stay_path)
      choice_probs[[j]] <- 1
    } else {
      choices[[j]] <- unname(paths_j)
      probs_j <- suppressWarnings(as.numeric(names(paths_j)))
      if(length(probs_j) != length(paths_j) ||
         any(!is.finite(probs_j)) ||
         sum(probs_j) <= 0){
        probs_j <- rep(1 / length(paths_j), length(paths_j))
      } else {
        probs_j <- probs_j / sum(probs_j)
      }
      choice_probs[[j]] <- probs_j
    }
  }
  
  index_grid <- expand.grid(
    lapply(choices, seq_along),
    KEEP.OUT.ATTRS = FALSE,
    stringsAsFactors = FALSE
  )
  
  scenarios <- vector("list", nrow(index_grid))
  for(s in seq_len(nrow(index_grid))){
    selected_paths <- vector("list", n_other)
    scenario_prob <- 1
    for(j in seq_len(n_other)){
      idx <- index_grid[s, j]
      selected_paths[[j]] <- choices[[j]][[idx]]
      scenario_prob <- scenario_prob * choice_probs[[j]][idx]
    }
    scenarios[[s]] <- list(
      paths = selected_paths,
      probability = scenario_prob
    )
  }
  scenarios
}

deterministic_tail_team_cost <- function(
    graph_i, agent_locs_tail, task_vec, p_v_pos,
    edge_costs_base, lambda_risk, infeasible = 40,
    steps_offset){
  tail_cost <- 0
  agent_pos <- as.integer(agent_locs_tail)
  task_remaining <- task_vec
  n_agents <- length(agent_pos)
  steps_offset <- as.numeric(steps_offset)
  
  max_iterations <- max(10, vcount(graph_i) * max(1, sum(task_remaining)))
  iteration <- 0
  
  while(any(task_remaining == 1)){
    iteration <- iteration + 1
    
    if(iteration > max_iterations){
      tail_cost <- tail_cost + infeasible * sum(task_remaining == 1)
      break
    }
    
    remaining_tasks <- which(task_remaining == 1)
    
    graph_tail <- graph_update(
      graph_i,
      ifelse(p_v_pos > 0.99, 1, 0)
    )
    
    tail_weights <- logrisk_edge_weights(
      graph_tail,
      p_v_pos,
      lambda_risk
    )
    
    assigned_task <- rep(NA_integer_, n_agents)
    path_vertices <- vector("list", n_agents)
    path_edges <- vector("list", n_agents)
    path_steps <- rep(Inf, n_agents)
    
    # Find each agent's deterministic base-policy path
    # to its currently preferred remaining task.
    for(a in seq_len(n_agents)){
      
      dists <- as.numeric(distances(
        graph_tail,
        v = agent_pos[a],
        to = remaining_tasks,
        weights = tail_weights,
        mode = "all"
      ))
      
      if(all(!is.finite(dists))) next
      
      winner <- which.min(dists)
      best_task <- remaining_tasks[winner]
      
      assigned_task[a] <- best_task
      
      if(agent_pos[a] == best_task){
        path_vertices[[a]] <- agent_pos[a]
        path_edges[[a]] <- integer(0)
        path_steps[a] <- 0
        next
      }
      
      sp <- shortest_paths(
        graph_tail,
        from = agent_pos[a],
        to = best_task,
        weights = tail_weights,
        mode = "all",
        output = "both"
      )
      
      vpath <- as.numeric(sp$vpath[[1]])
      epath <- as.numeric(sp$epath[[1]])
      
      if(length(vpath) <= 1 || length(epath) == 0) next
      
      path_vertices[[a]] <- vpath
      path_edges[[a]] <- epath
      path_steps[a] <- length(epath)
    }
    
    if(all(!is.finite(path_steps))){
      tail_cost <- tail_cost + infeasible * sum(task_remaining == 1)
      break
    }
    
    # Offset Handling
    # An agent that finished its explicit H-path earlier has additional base-policy steps
    adjusted_steps <- path_steps - steps_offset
    finite_adjusted <- adjusted_steps[is.finite(adjusted_steps)]
    
    # Some agent can finish a task entirely during its offset perid
    # we reduce its remaining offset, then replan in the next while iteration
    if(min(finite_adjusted) <= 0){
      movers <- which(
        is.finite(path_steps) &
          adjusted_steps <= 0 &
          path_steps > 0
      )
      
      if(length(movers) == 0){
        at_task <- which(is.finite(path_steps) & path_steps == 0)
        for(a in at_task){
          task_remaining[agent_pos[a]] <- 0
        }
        next
      }
      
      for(a in movers){
        move_steps <- path_steps[a]
        epath <- path_edges[[a]]
        vpath <- path_vertices[[a]]
        tail_cost <- tail_cost + sum(tail_weights[epath])
        
        agent_pos[a] <- vpath[move_steps + 1]
        steps_offset[a] <- max(steps_offset[a] - move_steps, 0)
        task_remaining[vpath[seq_len(move_steps + 1)]] <- 0
      }
      next
    }
    
    # All agents now advance to the next common plan time
    phase_steps <- min(finite_adjusted)
    for(a in seq_len(n_agents)){
      if(!is.finite(path_steps[a])) next
      if(path_steps[a] == 0){
        task_remaining[agent_pos[a]] <- 0
        next
      }
      
      move_steps <- min(
        phase_steps + steps_offset[a],
        path_steps[a]
      )
      if(move_steps <= 0) next
      
      epath <- path_edges[[a]]
      vpath <- path_vertices[[a]]
      
      tail_cost <- tail_cost + sum(tail_weights[epath[seq_len(move_steps)]])
      agent_pos[a] <- vpath[move_steps + 1]
      task_remaining[vpath[seq_len(move_steps + 1)]] <- 0
    }
    steps_offset <- rep(0, n_agents)
  }
  
  tail_cost
}

terminal_team_value <- function(
    graph_i, own_loc, own_steps, other_paths,
    task_vec, p_v_pos, edge_costs_base,
    lambda_risk, infeasible){
  
  other_locs <- integer(length(other_paths))
  other_steps <- integer(length(other_paths))
  
  for(j in seq_along(other_paths)){
    path_j <- other_paths[[j]]
    other_locs[j] <- tail(path_j, 1)
    used_j <- attr(path_j, "steps_used")
    other_steps[j] <- if(is.null(used_j)) length(path_j) - 1 else used_j
  }
  
  
  # Locations where agents enter the deterministic tail
  agent_locs_tail <- c(other_locs, own_loc)
  steps_used <- c(other_steps, own_steps)
  steps_offset <- max(steps_used) - steps_used
  
  task_tail <- task_vec
  task_tail[agent_locs_tail] <- 0
  
  for(path_j in other_paths){
    task_tail[unique(path_j)] <- 0
  }
  
  # Return only deterministic base-policy tail cost.
  deterministic_tail_team_cost(graph_i = graph_i,
                               agent_locs_tail = agent_locs_tail,
                               task_vec = task_tail,
                               p_v_pos = p_v_pos,
                               edge_costs_base = edge_costs_base,
                               lambda_risk = lambda_risk,
                               infeasible = infeasible,
                               steps_offset = steps_offset)
}

deterministic_branch_value <- function(
    graph_i, loc_current, task_i, p_current,
    depth_remaining, time_index, other_paths,
    task_vec, edge_costs_base, lambda_1, lambda_2,
    lambda_risk, infeasible, forced_edge = NULL){
  
  # ============================================================
  # TERMINAL CONDITION
  #
  # The explicit H-step action/outcome tree ends when:
  #
  #   1. depth_remaining = 0, or
  #   2. focal agent i reaches its currently selected task.
  #
  # From this point onward we use ONLY the deterministic
  # log-risk base-policy tail approximation.
  #
  # IMPORTANT:
  # No conflict penalty is calculated in the tail.
  # ============================================================
  if(depth_remaining <= 0 || loc_current == task_i){
    return(terminal_team_value(
      graph_i = graph_i,
      own_loc = loc_current,
      own_steps = time_index - 1,
      other_paths = other_paths,
      task_vec = task_vec,
      p_v_pos = p_current,
      edge_costs_base = edge_costs_base,
      lambda_risk = lambda_risk,
      infeasible = infeasible
    ))
  }
  
  # ============================================================
  # Evaluate ONE candidate action in the explicit H-step tree.
  #
  # Candidate:
  #
  #       loc_current -> next_vertex
  #
  # This generates:
  #
  #       BLOCKED branch
  #       CLEAR branch
  #
  # Conflict is evaluated here, at this explicit time step.
  # ============================================================
  evaluate_candidate_edge <- function(edge_id){
    
    endpoints <- ends(
      graph_i,
      edge_id,
      names = FALSE
    )
    
    next_vertex <- ifelse(
      endpoints[1] == loc_current,
      endpoints[2],
      endpoints[1]
    )
    
    
    # ----------------------------------------------------------
    # Current blockage probability of candidate destination.
    # ----------------------------------------------------------
    p_block <- pmin(
      pmax(
        p_current[next_vertex],
        0
      ),
      1
    )
    
    
    # ==========================================================
    # BLOCKED OUTCOME
    #
    # Attempt:
    #
    #       loc_current -> next_vertex
    #
    # fails, so realized transition is:
    #
    #       loc_current -> loc_current
    #
    # Costs:
    #
    #       lambda_1
    #       +
    #       conflict cost at this explicit step
    #       +
    #       future rollout value
    # ==========================================================
    blocked_value <- 0
    
    if(p_block > 0){
      
      p_blocked <- p_current
      p_blocked[next_vertex] <- 1
      
      
      # Conflict for the REALIZED blocked transition:
      #
      #       current -> current
      #
      # against the fixed predicted paths of other agents.
      blocked_conflict <- predicted_conflict_cost(from = loc_current,
                                                  to = loc_current,
                                                  time_index = time_index,
                                                  other_paths = other_paths,
                                                  lambda_2 = lambda_2)
      
      
      blocked_value <- lambda_1 + blocked_conflict + 
        deterministic_branch_value(graph_i = graph_i,
                                   loc_current = loc_current,
                                   task_i = task_i,
                                   p_current = p_blocked,
                                   
                                   depth_remaining =
                                     depth_remaining - 1,
                                   
                                   time_index =
                                     time_index + 1,
                                   
                                   other_paths = other_paths,
                                   task_vec = task_vec,
                                   edge_costs_base = edge_costs_base,
                                   lambda_1 = lambda_1,
                                   lambda_2 = lambda_2,
                                   lambda_risk = lambda_risk,
                                   infeasible = infeasible,
                                   
                                   # After the first action, future explicit actions are
                                   # again optimized over all feasible candidate edges.
                                   forced_edge = NULL)
    }
    
    
    # ==========================================================
    # CLEAR OUTCOME
    #
    # Realized transition:
    #
    #       loc_current -> next_vertex
    #
    # Costs:
    #
    #       base edge travel cost
    #       +
    #       conflict cost at this explicit step
    #       +
    #       future rollout value
    # ==========================================================
    clear_value <- 0
    
    if(p_block < 1){
      
      p_clear <- p_current
      p_clear[next_vertex] <- 0
      
      task_after_clear <- task_vec
      task_after_clear[next_vertex] <- 0
      
      clear_conflict <- predicted_conflict_cost(from = loc_current,
                                                to = next_vertex,
                                                time_index = time_index,
                                                other_paths = other_paths,
                                                lambda_2 = lambda_2)
      
      
      clear_value <- edge_costs_base[edge_id] + clear_conflict +
        deterministic_branch_value(graph_i = graph_i,
                                   loc_current = next_vertex,
                                   task_i = task_i,
                                   p_current = p_clear,
                                   
                                   depth_remaining =
                                     depth_remaining - 1,
                                   
                                   time_index =
                                     time_index + 1,
                                   
                                   other_paths = other_paths,
                                   task_vec = task_after_clear,
                                   edge_costs_base = edge_costs_base,
                                   lambda_1 = lambda_1,
                                   lambda_2 = lambda_2,
                                   lambda_risk = lambda_risk,
                                   infeasible = infeasible,
                                   
                                   forced_edge = NULL)
    }
    # ==========================================================
    # Expected value of this candidate action:
    #
    #   p(blocked) * blocked branch
    #
    #       +
    #
    #   p(clear)   * clear branch
    # ==========================================================
    p_block * blocked_value +
      (1 - p_block) * clear_value
  }
  
  
  # ============================================================
  # ROOT ACTION
  #
  # H_path_cost() already loops over every candidate first edge.
  # Therefore the first action is supplied through forced_edge.
  # ============================================================
  if(!is.null(forced_edge)){
    
    return(
      evaluate_candidate_edge(
        forced_edge
      )
    )
  }
  
  # ============================================================
  # INTERNAL ACTION BRANCHING
  #
  # We are still within the explicit H-step rollout.
  #
  # Unlike the previous code, we DO NOT use
  # choose_logrisk_action() here.
  #
  # Instead we evaluate EVERY feasible next action recursively
  # and select the minimum expected value.
  # ============================================================
  candidate_edges <- as.numeric(incident(graph_i,
                                         loc_current,
                                         mode = "all"))
  
  # No outgoing edge
  if(length(candidate_edges) == 0){
    return(
      infeasible + terminal_team_value(graph_i = graph_i,
                                       own_loc = loc_current,
                                       own_steps = time_index - 1,
                                       other_paths = other_paths,
                                       task_vec = task_vec,
                                       p_v_pos = p_current,
                                       edge_costs_base = edge_costs_base,
                                       lambda_risk = lambda_risk,
                                       infeasible = infeasible)
    )
  }
  
  # ------------------------------------------------------------
  # Destination vertex associated with every candidate edge.
  # ------------------------------------------------------------
  endpoints <- ends(
    graph_i,
    candidate_edges,
    names = FALSE
  )
  
  candidate_next_vertices <- ifelse(
    endpoints[, 1] == loc_current,
    endpoints[, 2],
    endpoints[, 1]
  )
  
  # ------------------------------------------------------------
  # Remove actions whose destination is already essentially
  # certainly blocked, or whose base edge is infeasible.
  # ------------------------------------------------------------
  feasible <- (p_current[candidate_next_vertices] <= 0.99 & 
                 is.finite(edge_costs_base[candidate_edges]))
  
  candidate_edges <- candidate_edges[feasible]
  
  
  if(length(candidate_edges) == 0){
    return(
      infeasible + terminal_team_value(graph_i = graph_i,
                                       own_loc = loc_current,
                                       own_steps = time_index - 1,
                                       other_paths = other_paths,
                                       task_vec = task_vec,
                                       p_v_pos = p_current,
                                       edge_costs_base = edge_costs_base,
                                       lambda_risk = lambda_risk,
                                       infeasible = infeasible)
    )
  }
  
  # ============================================================
  # FULL ACTION BRANCHING
  #
  # Every candidate action generates its own blocked/clear
  # outcome branches.
  # ============================================================
  candidate_values <- vapply(candidate_edges,
                             evaluate_candidate_edge,
                             numeric(1))
  
  # Bellman decision at this explicit tree node
  min(candidate_values)
}

H_path_cost <- function(
    graph_i, loc_i, path_i, agent_j_path, agent_j_start,
    task_i, p_v_pos, H, lambda_1, lambda_2, task_vec,
    lambda_risk = 1, infeasible = NULL){
  if(is.null(infeasible)){
    finite_base <- E(graph_i)$cost[is.finite(E(graph_i)$cost)]
    max_base <- if(length(finite_base) == 0) 1 else max(finite_base)
    infeasible <- max(30, 2 * vcount(graph_i) * max_base)
  }
  
  edge_costs_base <- E(graph_i)$cost
  D <- as.numeric(incident(graph_i, loc_i, mode = "all"))
  if(length(D) == 0) return(NULL)
  
  endpoints <- ends(graph_i, D, names = FALSE)
  edge_next_vertices <- ifelse(
    endpoints[, 1] == loc_i,
    endpoints[, 2],
    endpoints[, 1]
  )
  feasible <- p_v_pos[edge_next_vertices] <= 0.99 &
    is.finite(edge_costs_base[D])
  D <- D[feasible]
  edge_next_vertices <- edge_next_vertices[feasible]
  if(length(D) == 0) return(NULL)
  
  scenarios <- prediction_scenarios(
    agent_j_path = agent_j_path,
    agent_j_start = agent_j_start,
    H = H
  )
  
  edge_values <- rep(0, length(D))
  for(d in seq_along(D)){
    scenario_value <- 0
    for(scenario in scenarios){
      scenario_value <- scenario_value +
        scenario$probability * deterministic_branch_value(
          graph_i = graph_i,
          loc_current = loc_i,
          task_i = task_i,
          p_current = p_v_pos,
          depth_remaining = H,
          time_index = 1,
          other_paths = scenario$paths,
          task_vec = task_vec,
          edge_costs_base = edge_costs_base,
          lambda_1 = lambda_1,
          lambda_2 = lambda_2,
          lambda_risk = lambda_risk,
          infeasible = infeasible,
          forced_edge = D[d]
        )
    }
    edge_values[d] <- scenario_value
  }
  
  prev_loc_i <- if(length(path_i) >= 2) path_i[length(path_i) - 1] else NA
  if(!is.na(prev_loc_i) && prev_loc_i != loc_i){
    track_back <- which(edge_next_vertices == prev_loc_i)
    if(length(track_back) > 0){
      edge_values[track_back] <- edge_values[track_back] + 2
    }
  }
  
  winner <- which.min(edge_values)
  list(
    best_edge = D[winner],
    best_next_vertex = edge_next_vertices[winner],
    deterministic_value = edge_values[winner]
  )
}

###---SET 4 GENERAL HELPERS---###
prob_to_task <- function(graph_i, loc_j, task_i){
  # INPUT
  # graph_i: igraph object from ith perspective
  # loc_j: the possible location of jth agents from ith perspective
  # (one single j agent, not all other agents)
  # task_i: task status from ith perspective (complete vector of 0-1)
  # THIS IS A GEOMETRIC/NETWORK PROXIMITY MODEL
  
  # Find vertices with uncomplete tasks (task_i==1)
  uncomplete_index <- which(task_i==1)
  
  # Initialize result vector with NAs
  distances <- rep(NA, length(task_i))
  # Initialize probability vector with 0
  probs <- rep(0, length(task_i))
  
  # Compute shortest paths
  if(length(uncomplete_index)>0){
    shortest_path <- distances(graph_i, 
                               v=loc_j, to=uncomplete_index, 
                               mode="all")
    
    # Assign the distances
    distances[uncomplete_index] <- as.vector(shortest_path)
  }
  
  # Compute the probability
  weights <- exp(-distances)
  probs[uncomplete_index] <- weights / sum(weights)
  
  # OUTPUT
  # probs: a complete vector of probability from jth location to task
  # if no task, then assign 0
  return(probs)
}
graph_update <- function(graph_i, Z_v){
  # INPUT:
  # graph_i: igraph object from ith perspective
  # Z_v: vertex blockage status vector (1 for blockage, 0 for travesable)
  # (for all vertices)
  # (can be sampled from p_v_pos)
  
  # make a copy of graph to be modified
  graph_new <- graph_i
  
  # get edge list
  edges <- as_edgelist(graph_new, names=FALSE)
  
  # get current edge costs
  costs <- E(graph_new)$cost
  
  # for each edge, check if either endpoint is blocked
  blocked <- Z_v[edges[,1]] == 1 | Z_v[edges[,2]] == 1
  costs[blocked] <- Inf
  
  # update graph
  E(graph_new)$cost <- costs
  
  # OUTPUT
  # graph_new: the updated graph
  return(graph_new)
}

risk_adjusted_edge_weights <- function(graph_i, p_v_pos, epsilon = 1e-6){
  # Tie-break equal base-cost paths toward safer vertices without changing
  # the primary shortest-path objective.
  edges <- as_edgelist(graph_i, names = FALSE)
  base_cost <- E(graph_i)$cost
  edge_safety <- 1 - rowMeans(cbind(p_v_pos[edges[,1]], p_v_pos[edges[,2]]))
  base_cost - epsilon * edge_safety
}

risk_adjusted_shortest_path <- function(graph_i, from, to, p_v_pos, epsilon = 1e-6){
  if(from == to) return(from)
  
  adjusted_weights <- risk_adjusted_edge_weights(graph_i, p_v_pos, epsilon)
  sp <- shortest_paths(graph_i,
                       from = from,
                       to = to,
                       weights = adjusted_weights,
                       mode = "all",
                       output = "vpath")$vpath[[1]]
  
  as.numeric(sp)
}

H_Path_0 <- function(graph_i, loc_j, task_ij, p_v_pos, H, lambda_1,
                     lambda_risk = 1){
  deterministic_H_path(
    graph_i = graph_i,
    loc_i = loc_j,
    task_i = task_ij,
    p_v_pos = p_v_pos,
    H = H,
    lambda_risk = lambda_risk,
    other_paths = list(),
    lambda_2 = 0,
    infeasible = 40
  )
}

H_Path_1 <- function(graph_i, loc_j, loc_other, task_ij, task_other,  
                     p_v_pos, H, lambda_1, lambda_2,
                     lambda_risk = 1){
  other_paths <- vector("list", length(loc_other))
  for(k in seq_along(loc_other)){
    other_paths[[k]] <- H_Path_0(
      graph_i = graph_i,
      loc_j = loc_other[k],
      task_ij = task_other[k],
      p_v_pos = p_v_pos,
      H = H,
      lambda_1 = lambda_1,
      lambda_risk = lambda_risk
    )$vertices
  }
  
  deterministic_H_path(
    graph_i = graph_i,
    loc_i = loc_j,
    task_i = task_ij,
    p_v_pos = p_v_pos,
    H = H,
    lambda_risk = lambda_risk,
    other_paths = other_paths,
    lambda_2 = lambda_2,
    infeasible = 40
  )
}


######------             COMPLETE ALGORITHM            ------######
Alg_RARA <- function (graph, vertex_df, prob_df, task_df, task_global, 
                      alpha_0, beta_0, alpha_1, beta_1, theta_0_true, theta_1_true, nei_range,
                      loc_all, loc_other_df, type_other_df,
                      lambda_1, lambda_2,
                      lambda_risk, H, K,
                      cl_outer, cl_inner){
  # INPUT
  ### 1 - GRAPH INFO 
  # graph: igraph object 
  # vertex_df: dataframe vertex information with columns 
  # x-coor
  # y-coor
  # status_true
  # prob_df: dataframe probability information of each vertex being blocked- column represent agent
  # task_df: dataframe task status (0/1) - column represent agent
  # task_global: the vector contains most up-to-date global task status
  ### 2 - SENSOR INFO 
  # alpha_0, beta_0: parameters of Beta distribution (Z_v=0)
  # alpha_1, beta_1: parameters of Beta distribution (Z_v=1)
  # theta_0_true (Z*_v=1), theta_1_true (Z*_v=0): actual parameters to get sensor reading
  # nei_range: communication/sensor range
  ### 3 - AGENT INFO
  # loc_all: all agents' location (vertex index)
  # loc_other_df: dataframe for other agents' location - each column represent each agent's private belief
  # type_other_df: dataframe for other agents' type - each column represent each agent's private belief 
  ### 4 - SIMULATION SETTING
  # lambda_1, lambda_2: penalty weights for blockage/agent conflict
  # lambda_risk: deterministic log-survival risk weight
  # H: length of simulated path
  # K: top number of tasks to be considered for each j
  
  # STEP 1 - Initialization -------------------------------
  n_agents <- length(loc_all)
  
  # shared base graph (igraph)
  graph_base <- graph
  
  # per-agent sensor parameters
  a0 <- rep_len(alpha_0, n_agents)
  b0 <- rep_len(beta_0,  n_agents)
  a1 <- rep_len(alpha_1, n_agents)
  b1 <- rep_len(beta_1,  n_agents)
  
  # location, path, cost tracking
  loc_current <- loc_all
  path_record <- lapply(seq_len(n_agents), function(i) loc_current[i])
  cost_edge_total <- rep(0, n_agents)
  cost_blockage_total <- rep(0, n_agents)
  cost_conflict_total <- 0
  
  # initial sensor scan and update
  for(i in seq_len(n_agents)){
    loc_i <- loc_current[i]
    vdf_i <- vertex_df
    vdf_i$prob <- prob_df[, i]
    
    # distances from agent i's start location to all vertices
    loc_i_coords <- as.numeric(vdf_i[loc_i, c("x.coor", "y.coor")])
    dist_to_all <- sqrt(rowSums(
      (vdf_i[, c("x.coor", "y.coor")] -
         matrix(loc_i_coords, nrow = nrow(vdf_i), ncol = 2, byrow = TRUE))^2
    ))
    in_range_index <- which(dist_to_all <= nei_range)
    
    if(length(in_range_index) == 0){
      next
    }
    
    # unconfirmed vertices only
    unconfirmed_index <- in_range_index[
      vdf_i$prob[in_range_index] > 0 &
        vdf_i$prob[in_range_index] < 1
    ]
    
    # vectorized sensor readings
    true_status_in_range <- vdf_i$status_true[in_range_index]
    prob_obs <- ifelse(true_status_in_range == 1, theta_1_true, theta_0_true)
    y_obs <- rbinom(n = length(in_range_index), size = 1, prob = prob_obs)
    
    # Env_update_1: update blockage probabilities for unconfirmed vertices
    if(length(unconfirmed_index) > 0){
      unconfirmed_pos <- which(in_range_index %in% unconfirmed_index)
      y_obs_unconfirmed <- y_obs[unconfirmed_pos]
      l_v_vec <- log(vdf_i$prob[unconfirmed_index] /
                       (1 - vdf_i$prob[unconfirmed_index]))
      out_env <- Env_update_1(alpha_0 = a0[i], beta_0 = b0[i],
                              alpha_1 = a1[i], beta_1 = b1[i],
                              l_v = l_v_vec, y_v = y_obs_unconfirmed)
      vdf_i$prob[unconfirmed_index] <- out_env$prob
      prob_df[, i] <- vdf_i$prob
    }
    
    # Env_update_2: update sensor (Beta) parameters
    out_sensor <- Env_update_2(alpha_0 = a0[i], beta_0 = b0[i],
                               alpha_1 = a1[i], beta_1 = b1[i],
                               y_vec = y_obs,
                               p_vec = vdf_i$prob[in_range_index])
    a0[i] <- out_sensor$alpha_0; b0[i] <- out_sensor$beta_0
    a1[i] <- out_sensor$alpha_1; b1[i] <- out_sensor$beta_1
  }
  
  # STEP 2 - Main loop ------------------------------------
  step <- 0
  ComputingTime_track <- c()
  while (any(task_global==1)){
    start_time <- Sys.time()
    # the loop will stop once all task completed
    step <- step + 1
    
    # -- 2a per-agent one-step decision -------------------
    # export current state of all variables needed by workers
    clusterExport(cl_outer, varlist = c(
      # data objects
      "vertex_df", "prob_df", "task_df", "task_global",
      "a0", "b0", "a1", "b1",
      "loc_current", "path_record",
      "loc_other_df", "type_other_df",
      "graph_base", "n_agents",
      # scalar parameters
      "theta_0_true", "theta_1_true",
      "nei_range", "lambda_1", "lambda_2", "lambda_risk",
      "H", "K"
    ), envir = environment())
    
    step_outputs <- parLapply(cl_outer, seq_len(n_agents), function(i){
      
      # assemble agent i's private vertex_df view
      vdf_i <- vertex_df
      vdf_i$prob      <- prob_df[, i]
      vdf_i$task_true <- task_global
      vdf_i$task      <- task_df[, i]
      
      # assemble agent i's private belief about other agents
      others <- setdiff(seq_len(n_agents), i)
      agent_df_i <- data.frame(
        index    = others,
        type     = type_other_df[, i],
        location = loc_other_df[, i],
        stringsAsFactors = F
      )
      
      # one step decision
      Alg_OneStep(
        graph_i     = graph_base,
        vertex_df   = vdf_i,
        task_global = task_global,
        alpha_0 = a0[i], beta_0 = b0[i], alpha_1 = a1[i], beta_1 = b1[i],
        theta_0_true = theta_0_true, theta_1_true = theta_1_true,
        nei_range    = nei_range,
        loc_i        = loc_current[i], path_i = path_record[[i]],
        agent_df     = agent_df_i,
        lambda_1 = lambda_1, lambda_2 = lambda_2,
        lambda_risk = lambda_risk, H = H, K = K,
        cl_inner = cl_inner
      )
    })
    
    # update loc_current after all agents decided
    for(i in seq_len(n_agents)){
      loc_current[i] <- step_outputs[[i]]$next_vertex
    }
    
    # -- 2b global agent-conflict penalty -----------------
    path_df_step <- as.data.frame(
      do.call(cbind,
              lapply(seq_len(n_agents), function(i)
                c(path_record[[i]], step_outputs[[i]]$next_vertex)))
    )
    cost_conflict_total <- cost_conflict_total +
      Alg_agent_conflict(path_df_step, lambda_2)
    
    # -- 2c sync global task ------------------------------
    task_global_mat <- do.call(cbind,
                               lapply(step_outputs, function(o) o$task_global))
    task_global <- apply(task_global_mat, 1, min)
    
    # -- 2d commit moves and update per-agent state -------
    for (i in seq_len(n_agents)){
      out_i <- step_outputs[[i]]
      
      # costs, path update
      path_record[[i]] <- out_i$path
      cost_edge_total[i] <- cost_edge_total[i] + out_i$cost_edge
      cost_blockage_total[i] <- cost_blockage_total[i] + out_i$cost_conflict_blockage
      
      # update private beliefs directly into dataframe columns
      prob_df[,i] <- out_i$vertex_df$prob
      a0[i] <- out_i$alpha_0; b0[i] <- out_i$beta_0
      a1[i] <- out_i$alpha_1; b1[i] <- out_i$beta_1
      
      # agent beliefs
      others <- setdiff(seq_len(n_agents), i)
      actual_locs <- loc_current[others]
      predicted_locs <- out_i$agent_j_next
      
      # assemble agent i's private vertex_df view
      vdf_i <- vertex_df
      vdf_i$prob        <- prob_df[, i]
      vdf_i$task        <- task_df[, i]
      vdf_i$task_true   <- task_global
      
      # assemble agent i's private belief about other agents
      agent_df_i <- data.frame(
        index = others,
        type = type_other_df[, i],
        location = loc_other_df[, i],
        stringsAsFactors = F
      )
      
      agent_upd <- Agent_update(
        loc_i = loc_current[i],
        index_i = i,
        agent_df = agent_df_i,
        other_agent_pred = predicted_locs,
        other_agent_actual = actual_locs,
        nei_range = nei_range,
        vertex_df = vdf_i,
        task_global = task_global
      )
      
      loc_other_df[,i] <- agent_upd$agent_df$location
      type_other_df[,i] <- agent_upd$agent_df$type
      task_df[,i] <- agent_upd$vertex_df$task
    }
    end_time <- Sys.time()
    ComputingTime_track <- c(ComputingTime_track, as.numeric(difftime(end_time, start_time, units = "secs")))
    if(step>=50){
      break
    }
  }
  
  # STEP 3 - Output ---------------------------------------
  output <- list(loc_final = loc_current,
                 path_record = path_record,
                 n_step = step,
                 cost_edge_per_agent = cost_edge_total,
                 cost_blockage_per_agent = cost_blockage_total,
                 cost_conflict_agent = cost_conflict_total,
                 ComputingTime = ComputingTime_track,
                 remaining_tasks = sum(task_global == 1))
  
  return(output)
  
}

#---------------------------------------------------------------
# SIMULATION SETTINGS
#
# Ablation: level-0 only. All other agents are modeled as level-0
# (no priority-informed level-1). All other algorithm
# components are identical to the full proposed strategy.
# Runs are capped at 50 decision steps; instances not completed
# within the cap are reported as incomplete.
#
# The algorithm functions above are shared across all settings.
# The following simulation runs G8_D (8x8, 4 agents, 6 tasks).
#
# Other settings:
#           Agents  Tasks  nei_range  cl_outer  cl_inner
# G8_L         3      4        4         3         3
# G8_D         4      6        4         4         3
# G16_L        4      6        8         4         3
# G16_D        5     10        8         5         4
#
# Common parameters:
# H = 2, K = 2, lambda_1 = 3, lambda_2 = 5
# lambda_risk = 3
# theta_0_true = 0.2, theta_1_true = 0.8
# Beta priors: (alpha_0, beta_0) = (2, 4)
#              (alpha_1, beta_1) = (4, 2)
#
# S1: 50 instances with distinct nearby starting locations
# S2: 50 instances allowing shared starting locations
#
# To run another setting, change the environment RDS file,
# observation range, cluster sizes, and output filename.
#---------------------------------------------------------------
######------             SIMULATION START              ------######
record_metric <- data.frame("Step"         = rep(NA, 100),
                            "CostEdge"     = rep(NA, 100),
                            "CostBlock"    = rep(NA, 100),
                            "CostConflict" = rep(NA, 100),
                            "Time"         = rep(NA, 100),
                            "Remaining"    = rep(NA, 100))

environments <- readRDS("G8_D_S1_environments_100.rds")

set.seed(2028)
cl_outer <- makeCluster(4)
clusterSetRNGStream(cl_outer, iseed = 1014)
clusterExport(cl_outer, c("Alg_OneStep","H_Path_0","H_Path_1","H_path_cost",
                          "deterministic_tail_team_cost","terminal_team_value",
                          "deterministic_branch_value","deterministic_H_path",
                          "prediction_scenarios","choose_logrisk_action",
                          "predicted_conflict_cost","logrisk_vertex_cost",
                          "logrisk_edge_weights","graph_update","prob_to_task",
                          "risk_adjusted_edge_weights","risk_adjusted_shortest_path",
                          "Env_update_1","Env_update_2","Agent_update"))
clusterEvalQ(cl_outer, { library(igraph); library(parallel) })
clusterEvalQ(cl_outer, {
  cl_inner <- makeCluster(3)
  clusterSetRNGStream(cl_inner, iseed = 507)
  clusterExport(cl_inner, c("H_Path_0","H_Path_1","H_path_cost",
                            "deterministic_tail_team_cost","terminal_team_value",
                            "deterministic_branch_value","deterministic_H_path",
                            "prediction_scenarios","choose_logrisk_action",
                            "predicted_conflict_cost","logrisk_vertex_cost",
                            "logrisk_edge_weights","graph_update",
                            "risk_adjusted_edge_weights","risk_adjusted_shortest_path",
                            "prob_to_task"))
  clusterEvalQ(cl_inner, library(igraph))
})


for(graph_index in 1:50){
  
  print(graph_index)
  env <- environments[[graph_index]]
  
  graph       <- env$graph
  vertex_df   <- env$vertex_df
  prob_df     <- env$prob_df
  prob_df[prob_df > 0] <- 0.5
  
  task_df     <- env$task_df
  task_global <- env$task_global
  
  info_block  <- env$info_block
  info_task   <- env$info_task
  
  loc_all       <- env$loc_all
  loc_other_df  <- env$loc_other_df
  type_other_df <- env$type_other_df
  type_other_df[,] <- 0
  
  alpha_0 <- 2; beta_0 <- 4
  alpha_1 <- 4; beta_1 <- 2
  theta_0_true <- 0.2; theta_1_true <- 0.8
  
  nei_range <- 4
  lambda_1  <- 3; lambda_2 <- 5
  lambda_risk <- 3
  H <- 2
  K <- 2
  
  
  OUTPUT <- Alg_RARA(graph, vertex_df, prob_df, task_df, task_global, 
                     alpha_0, beta_0, alpha_1, beta_1, theta_0_true, theta_1_true, nei_range,
                     loc_all, loc_other_df, type_other_df,
                     lambda_1, lambda_2,
                     lambda_risk, H, K,
                     cl_outer, cl_inner)
  
  record_metric$Step[graph_index] <- OUTPUT$n_step
  record_metric$CostEdge[graph_index] <- sum(OUTPUT$cost_edge_per_agent)
  record_metric$CostBlock[graph_index] <- sum(OUTPUT$cost_blockage_per_agent)
  record_metric$CostConflict[graph_index] <- sum(OUTPUT$cost_conflict_agent)
  record_metric$Time[graph_index] <- mean(OUTPUT$ComputingTime)
  record_metric$Remaining[graph_index] <- OUTPUT$remaining_tasks
  write.table(record_metric, "G8_S1_H2_Level0.txt", sep = "\t", row.names = FALSE, col.names = TRUE)
}

clusterEvalQ(cl_outer, stopCluster(cl_inner))
stopCluster(cl_outer)



######------             SIMULATION START              ------######
record_metric <- data.frame("Step"         = rep(NA, 100),
                            "CostEdge"     = rep(NA, 100),
                            "CostBlock"    = rep(NA, 100),
                            "CostConflict" = rep(NA, 100),
                            "Time"         = rep(NA, 100),
                            "Remaining"    = rep(NA, 100))

environments <- readRDS("G8_D_S2_environments_100.rds")

set.seed(2028)
cl_outer <- makeCluster(4)
clusterSetRNGStream(cl_outer, iseed = 1014)
clusterExport(cl_outer, c("Alg_OneStep","H_Path_0","H_Path_1","H_path_cost",
                          "deterministic_tail_team_cost","terminal_team_value",
                          "deterministic_branch_value","deterministic_H_path",
                          "prediction_scenarios","choose_logrisk_action",
                          "predicted_conflict_cost","logrisk_vertex_cost",
                          "logrisk_edge_weights","graph_update","prob_to_task",
                          "risk_adjusted_edge_weights","risk_adjusted_shortest_path",
                          "Env_update_1","Env_update_2","Agent_update"))
clusterEvalQ(cl_outer, { library(igraph); library(parallel) })
clusterEvalQ(cl_outer, {
  cl_inner <- makeCluster(3)
  clusterSetRNGStream(cl_inner, iseed = 507)
  clusterExport(cl_inner, c("H_Path_0","H_Path_1","H_path_cost",
                            "deterministic_tail_team_cost","terminal_team_value",
                            "deterministic_branch_value","deterministic_H_path",
                            "prediction_scenarios","choose_logrisk_action",
                            "predicted_conflict_cost","logrisk_vertex_cost",
                            "logrisk_edge_weights","graph_update",
                            "risk_adjusted_edge_weights","risk_adjusted_shortest_path",
                            "prob_to_task"))
  clusterEvalQ(cl_inner, library(igraph))
})


for(graph_index in 1:50){

  print(graph_index)
  env <- environments[[graph_index]]
  
  graph       <- env$graph
  vertex_df   <- env$vertex_df
  prob_df     <- env$prob_df
  prob_df[prob_df > 0] <- 0.5

  task_df     <- env$task_df
  task_global <- env$task_global
  
  info_block  <- env$info_block
  info_task   <- env$info_task
  
  loc_all       <- env$loc_all
  loc_other_df  <- env$loc_other_df
  type_other_df <- env$type_other_df
  type_other_df[,] <- 0
  
  alpha_0 <- 2; beta_0 <- 4
  alpha_1 <- 4; beta_1 <- 2
  theta_0_true <- 0.2; theta_1_true <- 0.8
  
  nei_range <- 4
  lambda_1  <- 3; lambda_2 <- 5
  lambda_risk <- 3
  H <- 2
  K <- 2
  
  
  OUTPUT <- Alg_RARA(graph, vertex_df, prob_df, task_df, task_global, 
                     alpha_0, beta_0, alpha_1, beta_1, theta_0_true, theta_1_true, nei_range,
                     loc_all, loc_other_df, type_other_df,
                     lambda_1, lambda_2,
                     lambda_risk, H, K,
                     cl_outer, cl_inner)
  
  record_metric$Step[graph_index] <- OUTPUT$n_step
  record_metric$CostEdge[graph_index] <- sum(OUTPUT$cost_edge_per_agent)
  record_metric$CostBlock[graph_index] <- sum(OUTPUT$cost_blockage_per_agent)
  record_metric$CostConflict[graph_index] <- sum(OUTPUT$cost_conflict_agent)
  record_metric$Time[graph_index] <- mean(OUTPUT$ComputingTime)
  record_metric$Remaining[graph_index] <- OUTPUT$remaining_tasks
  write.table(record_metric, "G8_S2_H2_Level0.txt", sep = "\t", row.names = FALSE, col.names = TRUE)
}

clusterEvalQ(cl_outer, stopCluster(cl_inner))
stopCluster(cl_outer)
