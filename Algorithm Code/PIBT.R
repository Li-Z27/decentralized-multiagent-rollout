#!/usr/bin/env Rscript
library(igraph)

######------ PRIORITY INHERITANCE WITH BACKTRACKING ------######

###---SET 1 UNCERTAINTY UPDATE ---###
Env_update_1 <- function(alpha_0, beta_0, alpha_1, beta_1, l_v, y_v){
  theta_1 <- alpha_1/(alpha_1 + beta_1)
  theta_0 <- alpha_0/(alpha_0 + beta_0)
  
  l_v_pos <- ifelse(
    y_v == 1,
    l_v + log(theta_1/theta_0),
    l_v + log((1 - theta_1)/(1 - theta_0))
  )
  p_v_pos <- exp(l_v_pos)/(1 + exp(l_v_pos))
  
  list(logodds = l_v_pos, prob = p_v_pos)
}

Env_update_2 <- function(alpha_0, beta_0, alpha_1, beta_1, y_vec, p_vec){
  alpha_1_pos <- alpha_1 + sum(p_vec*y_vec)
  beta_1_pos  <- beta_1  + sum(p_vec*(1 - y_vec))
  alpha_0_pos <- alpha_0 + sum((1 - p_vec)*y_vec)
  beta_0_pos  <- beta_0  + sum((1 - p_vec)*(1 - y_vec))
  
  list(
    alpha_0 = alpha_0_pos, beta_0 = beta_0_pos,
    alpha_1 = alpha_1_pos, beta_1 = beta_1_pos
  )
}

graph_update <- function(graph_i, Z_v){
  graph_new <- graph_i
  edges <- as_edgelist(graph_new, names = FALSE)
  costs <- E(graph_new)$cost
  blocked <- Z_v[edges[,1]] == 1 | Z_v[edges[,2]] == 1
  costs[blocked] <- Inf
  E(graph_new)$cost <- costs
  graph_new
}

Alg_agent_conflict <- function(path_df, lambda_2){
  n_steps <- nrow(path_df)
  prev_loc <- as.numeric(path_df[n_steps - 1, ])
  curr_loc <- as.numeric(path_df[n_steps, ])
  
  type1_matrix <- outer(curr_loc, curr_loc, "==")
  type2_matrix <- outer(prev_loc, curr_loc, "==") &
    outer(curr_loc, prev_loc, "==")
  
  conflict_matrix <- type1_matrix | type2_matrix
  n_conflicts <- sum(conflict_matrix[upper.tri(conflict_matrix)])
  n_conflicts*lambda_2
}

###---SET 2 PIBT VALUATION FUNCTIONS---###

build_pibt_graph_cache <- function(graph_i){
  n_vertices <- vcount(graph_i)
  neighbor_list <- vector("list", n_vertices)
  edge_id_list <- vector("list", n_vertices)
  
  for(v in seq_len(n_vertices)){
    nbr <- as.integer(neighbors(graph_i, v))
    neighbor_list[[v]] <- nbr
    edge_id_list[[v]] <- if(length(nbr) == 0){
      integer(0)
    } else {
      as.integer(get.edge.ids(
        graph_i,
        as.vector(rbind(rep.int(v, length(nbr)), nbr))
      ))
    }
  }
  
  list(neighbors = neighbor_list, edge_ids = edge_id_list)
}

minimum_shortest_path_risk_map <- function(
    graph_i, target, p_v_pos, dist_to_target,
    graph_cache = NULL, edge_cost_vector = NULL){
  
  n_vertices <- vcount(graph_i)
  if(is.null(graph_cache)){
    graph_cache <- build_pibt_graph_cache(graph_i)
  }
  if(is.null(edge_cost_vector)){
    edge_cost_vector <- E(graph_i)$cost
  }
  risk_sum <- rep(Inf, n_vertices)
  path_steps <- rep(Inf, n_vertices)
  risk_map <- rep(Inf, n_vertices)
  
  risk_sum[target] <- 0
  path_steps[target] <- 0
  risk_map[target] <- 0
  
  finite_vertices <- which(is.finite(dist_to_target))
  processing_order <- finite_vertices[
    order(dist_to_target[finite_vertices], finite_vertices)
  ]
  
  for(v in processing_order){
    if(v == target) next
    
    nbr <- graph_cache$neighbors[[v]]
    if(length(nbr) == 0) next
    
    edge_ids <- graph_cache$edge_ids[[v]]
    edge_costs <- edge_cost_vector[edge_ids]
    
    eligible <- which(
      is.finite(edge_costs) &
        is.finite(dist_to_target[nbr]) &
        abs(
          edge_costs + dist_to_target[nbr] - dist_to_target[v]
        ) < 1e-9
    )
    if(length(eligible) == 0) next
    
    next_vertices <- nbr[eligible]
    candidate_sums <- risk_sum[next_vertices] +
      ifelse(next_vertices == target, 0, p_v_pos[next_vertices])
    valid <- which(is.finite(candidate_sums))
    if(length(valid) == 0) next
    
    # All shortest paths have the same step count on the unit-cost grids.
    chosen <- valid[
      order(candidate_sums[valid], next_vertices[valid])
    ][1]
    next_vertex <- next_vertices[chosen]
    
    risk_sum[v] <- candidate_sums[chosen]
    path_steps[v] <- path_steps[next_vertex] + 1
    interior_count <- max(path_steps[v] - 1, 0)
    risk_map[v] <- if(interior_count == 0){
      0
    } else {
      risk_sum[v]/interior_count
    }
  }
  
  risk_map
}

risk_adjusted_values <- function(
    graph_i, starts, targets, p_v_pos, graph_cache = NULL,
    return_all = FALSE){
  if(length(starts) == 0 || length(targets) == 0){
    return(list(
      distance = matrix(numeric(0), nrow = length(starts)),
      risk = matrix(numeric(0), nrow = length(starts)),
      adjusted = matrix(numeric(0), nrow = length(starts)),
      all_distance = matrix(numeric(0), nrow = vcount(graph_i)),
      all_risk = matrix(numeric(0), nrow = vcount(graph_i))
    ))
  }
  if(is.null(graph_cache)){
    graph_cache <- build_pibt_graph_cache(graph_i)
  }
  edge_cost_vector <- E(graph_i)$cost
  
  all_vertex_distances <- distances(
    graph_i,
    v = V(graph_i),
    to = targets,
    weights = E(graph_i)$cost,
    mode = "all"
  )
  all_vertex_distances <- matrix(
    as.numeric(all_vertex_distances),
    nrow = vcount(graph_i),
    ncol = length(targets)
  )
  dist_mat <- all_vertex_distances[starts, , drop = FALSE]
  
  all_vertex_risks <- matrix(
    Inf,
    nrow = vcount(graph_i),
    ncol = length(targets)
  )
  for(g in seq_along(targets)){
    all_vertex_risks[, g] <- minimum_shortest_path_risk_map(
      graph_i = graph_i,
      target = targets[g],
      p_v_pos = p_v_pos,
      dist_to_target = all_vertex_distances[, g],
      graph_cache = graph_cache,
      edge_cost_vector = edge_cost_vector
    )
  }
  risk_mat <- all_vertex_risks[starts, , drop = FALSE]
  
  # shortest distance first, then minimum risk among equally short paths.
  adjusted_mat <- dist_mat - (1 - risk_mat)
  output <- list(
    distance = dist_mat,
    risk = risk_mat,
    adjusted = adjusted_mat
  )
  if(return_all){
    output$all_distance <- all_vertex_distances
    output$all_risk <- all_vertex_risks
  }
  output
}

# Compute each agent's optimistic distances and risk maps once per step.
# (also target selection and adjacent-candidate ranking).
prepare_pibt_agent_valuation <- function(
    graph_i, loc_i, task_i, p_v_pos, graph_cache){
  incomplete_tasks <- which(task_i == 1)
  candidates <- unique(c(loc_i, graph_cache$neighbors[[loc_i]]))
  candidates <- candidates[
    candidates == loc_i | p_v_pos[candidates] <= 0.99
  ]
  
  if(length(incomplete_tasks) == 0){
    return(list(
      target = NA_integer_,
      candidates = c(loc_i, sort(setdiff(candidates, loc_i)))
    ))
  }
  
  Z_optimistic <- ifelse(p_v_pos > 0.99, 1, 0)
  graph_optimistic <- graph_update(graph_i, Z_optimistic)
  values <- risk_adjusted_values(
    graph_i = graph_optimistic,
    starts = loc_i,
    targets = incomplete_tasks,
    p_v_pos = p_v_pos,
    graph_cache = graph_cache,
    return_all = TRUE
  )
  
  task_distances <- as.numeric(values$all_distance[loc_i, ])
  task_risks <- as.numeric(values$all_risk[loc_i, ])
  reachable <- which(is.finite(task_distances))
  
  if(length(reachable) == 0){
    return(list(
      target = NA_integer_,
      candidates = c(loc_i, sort(setdiff(candidates, loc_i)))
    ))
  }
  
  best_col <- reachable[
    order(
      task_distances[reachable],
      task_risks[reachable],
      incomplete_tasks[reachable]
    )
  ][1]
  target_i <- incomplete_tasks[best_col]
  
  candidate_distances <- values$all_distance[candidates, best_col]
  candidate_risks <- values$all_risk[candidates, best_col]
  candidate_order <- candidates[
    order(
      candidate_distances,
      candidate_risks,
      candidates,
      na.last = TRUE
    )
  ]
  
  list(target = target_i, candidates = candidate_order)
}

# PIBT requires one current target per agent. 
# Tasks remain unassigned, so each agent independently selects the closest optimistic task. 
# Risk breaks ties.
select_pibt_target <- function(graph_i, loc_i, task_i, p_v_pos){
  incomplete_tasks <- which(task_i == 1)
  if(length(incomplete_tasks) == 0) return(NA_integer_)
  
  Z_optimistic <- ifelse(p_v_pos > 0.99, 1, 0)
  graph_optimistic <- graph_update(graph_i, Z_optimistic)
  
  values <- risk_adjusted_values(
    graph_i = graph_optimistic,
    starts = loc_i,
    targets = incomplete_tasks,
    p_v_pos = p_v_pos
  )
  
  task_distances <- as.numeric(values$distance[1, ])
  task_risks <- as.numeric(values$risk[1, ])
  reachable <- which(is.finite(task_distances))
  if(length(reachable) == 0) return(NA_integer_)
  
  best <- reachable[
    order(
      task_distances[reachable],
      task_risks[reachable],
      incomplete_tasks[reachable]
    )
  ][1]
  incomplete_tasks[best]
}

rank_pibt_candidates <- function(graph_i, loc_i, target_i, p_v_pos){
  candidates <- unique(c(loc_i, as.integer(neighbors(graph_i, loc_i))))
  
  # Vertices blocked are infeasible,
  # the current location remains available as a wait action.
  candidates <- candidates[
    candidates == loc_i | p_v_pos[candidates] <= 0.99
  ]
  
  if(length(candidates) == 0) return(loc_i)
  if(is.na(target_i)){
    return(c(loc_i, sort(setdiff(candidates, loc_i))))
  }
  
  Z_optimistic <- ifelse(p_v_pos > 0.99, 1, 0)
  graph_optimistic <- graph_update(graph_i, Z_optimistic)
  values <- risk_adjusted_values(
    graph_i = graph_optimistic,
    starts = candidates,
    targets = target_i,
    p_v_pos = p_v_pos
  )
  candidate_distances <- as.numeric(values$distance[, 1])
  candidate_risks <- as.numeric(values$risk[, 1])
  
  candidates[
    order(candidate_distances, candidate_risks, candidates, na.last = TRUE)
  ]
}

###---SET 3 PRIORITY INHERITANCE AND BACKTRACKING---###

is_valid_pibt_assignment <- function(graph_i, loc_all, next_loc){
  if(length(next_loc) != length(loc_all) || anyNA(next_loc)){
    return(FALSE)
  }
  
  if(anyDuplicated(next_loc)){
    return(FALSE)
  }
  
  adjacent <- mapply(function(from, to){
    from == to || get.edge.ids(graph_i, c(from, to)) != 0
  }, loc_all, next_loc)
  if(!all(adjacent)) return(FALSE)
  
  n_agents <- length(loc_all)
  if(n_agents >= 2){
    for(i in seq_len(n_agents - 1)){
      for(j in (i + 1):n_agents){
        if(loc_all[i] != loc_all[j] &&
           next_loc[i] == loc_all[j] &&
           next_loc[j] == loc_all[i]){
          return(FALSE)
        }
      }
    }
  }
  
  TRUE
}

# Select collision-free next locations recursively. 
# A lower-priority agent occupying a requested vertex is planned immediately and 
# temporarily inherits the requester's priority. 
# Failed branches restore the previous assignment state and 
# the requester tries its next candidate.
pibt_plan_step <- function(
    graph_i, loc_all, task_df, prob_df, priority_age, graph_cache){
  n_agents <- length(loc_all)
  n_vertices <- vcount(graph_i)
  
  agent_valuations <- lapply(seq_len(n_agents), function(i){
    prepare_pibt_agent_valuation(
      graph_i = graph_i,
      loc_i = loc_all[i],
      task_i = task_df[, i],
      p_v_pos = prob_df[, i],
      graph_cache = graph_cache
    )
  })
  targets <- vapply(agent_valuations, `[[`, integer(1), "target")
  candidate_order <- lapply(agent_valuations, `[[`, "candidates")
  
  # Dynamic PIBT priority.
  priority <- priority_age + (n_agents - seq_len(n_agents))/(n_agents + 1)
  
  undecided <- rep(TRUE, n_agents)
  next_loc <- rep(NA_integer_, n_agents)
  reserved <- rep(FALSE, n_vertices)
  planning_failure <- rep(FALSE, n_agents)
  
  assign_agent <- function(i, parent = NA_integer_){
    start_undecided <- undecided
    start_next <- next_loc
    start_reserved <- reserved
    
    undecided[i] <<- FALSE
    candidates <- candidate_order[[i]]
    
    # Prevent a two-agent edge swap with the agent that requested this move.
    if(!is.na(parent)){
      candidates <- setdiff(candidates, loc_all[parent])
    }
    
    for(candidate in candidates){
      if(reserved[candidate]) next
      
      branch_undecided <- undecided
      branch_next <- next_loc
      branch_reserved <- reserved
      reserved[candidate] <<- TRUE
      
      occupants <- setdiff(which(loc_all == candidate), i)
      undecided_occupants <- occupants[undecided[occupants]]
      decided_occupants <- setdiff(occupants, undecided_occupants)
      
      branch_valid <- TRUE
      
      if(length(decided_occupants) > 0){
        occupant_stays <- is.na(next_loc[decided_occupants]) |
          next_loc[decided_occupants] == candidate
        edge_swap <- next_loc[decided_occupants] == loc_all[i]
        edge_swap[is.na(edge_swap)] <- FALSE
        if(any(occupant_stays) || any(edge_swap)){
          branch_valid <- FALSE
        }
      }
      
      # Standard PIBT recursively displaces one blocking agent. 
      # If multiple undecided agents share the vertex, this branch is rejected.
      if(branch_valid && length(undecided_occupants) > 1){
        branch_valid <- FALSE
      }
      
      if(branch_valid && length(undecided_occupants) == 1){
        blocker <- undecided_occupants[1]
        branch_valid <- assign_agent(blocker, parent = i)
      }
      
      if(branch_valid){
        next_loc[i] <<- candidate
        return(TRUE)
      }
      
      # Backtracking: undo all assignments created by this candidate branch.
      undecided <<- branch_undecided
      next_loc <<- branch_next
      reserved <<- branch_reserved
    }
    
    undecided <<- start_undecided
    next_loc <<- start_next
    reserved <<- start_reserved
    FALSE
  }
  
  while(any(undecided)){
    available <- which(undecided)
    i <- available[order(-priority[available], available)][1]
    
    if(!assign_agent(i)){
      # when the standard PIBT assumptions may not hold.
      planning_failure[i] <- TRUE
      undecided[i] <- FALSE
      next_loc[i] <- loc_all[i]
      if(!reserved[loc_all[i]]) reserved[loc_all[i]] <- TRUE
    }
  }
  
  # Standard PIBT: no additional centralized repair.
  # With co-located agents (shared starts, or after a blocked move),
  # the plan may not be collision-free; the resulting conflicts are
  # charged with lambda_2 at execution, as in the proposed method.
  list(
    next_vertex = next_loc,
    target = targets,
    priority = priority,
    planning_failure = planning_failure
  )
}

###---SET 4 EXECUTION UNDER UNKNOWN BLOCKAGES---###

# Standard PIBT assumes known traversability.
# Here, an attempted vertex may be blocked.
# Plans are executed under the same rule as the proposed method:
# all agents attempt their planned moves simultaneously; a blocked agent
# stays in place (lambda_1), and resulting agent conflicts are charged
# (lambda_2) by Alg_agent_conflict. No dependent-move cancellation.
execute_pibt_moves <- function(graph_i, loc_all, planned_next, status_true){
  n_agents <- length(loc_all)
  actual_next <- planned_next

  attempted_move <- planned_next != loc_all
  blocked_attempt <- attempted_move & status_true[planned_next] == 1
  actual_next[blocked_attempt] <- loc_all[blocked_attempt]

  edge_cost <- rep(0, n_agents)
  for(i in seq_len(n_agents)){
    if(actual_next[i] == loc_all[i]) next
    edge_id <- get.edge.ids(graph_i, c(loc_all[i], actual_next[i]))
    if(edge_id != 0){
      edge_cost[i] <- E(graph_i)[edge_id]$cost
    }
  }
  
  list(
    actual_next = actual_next,
    edge_cost = edge_cost,
    blocked_attempt = blocked_attempt
  )
}

# Waiting - a standard PIBT collision-avoidance action. 
# Charge one unit for an active agent that spends the step waiting, 
# so free waiting does not advantage PIBT relative to other methods.
active_wait_cost <- function(
    loc_before, loc_after, target, blocked_attempt, unit_cost = 1){
  
  active <- !is.na(target)
  waited <- loc_after == loc_before
  charge_wait <- active & waited & !blocked_attempt
  
  as.numeric(charge_wait)*unit_cost
}

###---SET 5 SENSING AND BELIEF UPDATE (PRESERVED)---###

update_agent_observation <- function(
    loc_i, vertex_df, p_vec, task_vec, task_global,
    alpha_0, beta_0, alpha_1, beta_1,
    theta_0_true, theta_1_true, nei_range){
  
  loc_coords <- as.numeric(vertex_df[loc_i, c("x.coor", "y.coor")])
  dist_to_all <- sqrt(rowSums(
    (vertex_df[, c("x.coor", "y.coor")] -
       matrix(loc_coords, nrow = nrow(vertex_df), ncol = 2, byrow = TRUE))^2
  ))
  in_range <- which(dist_to_all <= nei_range)
  
  if(length(in_range) == 0){
    return(list(
      prob = p_vec, task = task_vec,
      alpha_0 = alpha_0, beta_0 = beta_0,
      alpha_1 = alpha_1, beta_1 = beta_1
    ))
  }
  
  unconfirmed <- in_range[
    p_vec[in_range] > 0 & p_vec[in_range] < 1
  ]
  
  true_status <- vertex_df$status_true[in_range]
  observation_prob <- ifelse(
    true_status == 1, theta_1_true, theta_0_true
  )
  y_obs <- rbinom(length(in_range), size = 1, prob = observation_prob)
  
  if(length(unconfirmed) > 0){
    unconfirmed_pos <- which(in_range %in% unconfirmed)
    logodds <- log(p_vec[unconfirmed]/(1 - p_vec[unconfirmed]))
    
    env_out <- Env_update_1(
      alpha_0 = alpha_0, beta_0 = beta_0,
      alpha_1 = alpha_1, beta_1 = beta_1,
      l_v = logodds,
      y_v = y_obs[unconfirmed_pos]
    )
    p_vec[unconfirmed] <- env_out$prob
  }
  
  task_vec[in_range] <- task_global[in_range]
  
  sensor_out <- Env_update_2(
    alpha_0 = alpha_0, beta_0 = beta_0,
    alpha_1 = alpha_1, beta_1 = beta_1,
    y_vec = y_obs,
    p_vec = p_vec[in_range]
  )
  
  list(
    prob = p_vec, task = task_vec,
    alpha_0 = sensor_out$alpha_0, beta_0 = sensor_out$beta_0,
    alpha_1 = sensor_out$alpha_1, beta_1 = sensor_out$beta_1
  )
}

######------ COMPLETE PIBT ALGORITHM ------######
Alg_PIBT <- function(
    graph, vertex_df, prob_df, task_df, task_global,
    alpha_0, beta_0, alpha_1, beta_1,
    theta_0_true, theta_1_true, nei_range,
    loc_all, lambda_1, lambda_2,
    max_steps = 1000){
  
  n_agents <- length(loc_all)
  n_vertices <- vcount(graph)
  
  if(nrow(vertex_df) != n_vertices ||
     nrow(prob_df) != n_vertices ||
     nrow(task_df) != n_vertices ||
     length(task_global) != n_vertices){
    stop("Vertex-level inputs do not match the graph vertex count.")
  }
  if(ncol(prob_df) != n_agents || ncol(task_df) != n_agents){
    stop("prob_df and task_df must contain one column per agent.")
  }
  if(any(loc_all < 1 | loc_all > n_vertices)){
    stop("loc_all contains an invalid vertex index.")
  }
  if(max_steps < 1){
    stop("max_steps must be at least 1.")
  }
  
  finite_edge_costs <- E(graph)$cost[is.finite(E(graph)$cost)]
  unique_edge_costs <- unique(round(finite_edge_costs, 12))
  if(length(unique_edge_costs) != 1 || unique_edge_costs <= 0){
    stop(
      "The PIBT risk tie-break currently requires equal positive edge costs."
    )
  }
  graph_cache <- build_pibt_graph_cache(graph)
  
  a0 <- rep_len(alpha_0, n_agents)
  b0 <- rep_len(beta_0, n_agents)
  a1 <- rep_len(alpha_1, n_agents)
  b1 <- rep_len(beta_1, n_agents)
  
  loc_current <- as.integer(loc_all)
  path_record <- lapply(seq_len(n_agents), function(i) loc_current[i])
  cost_edge_total <- rep(0, n_agents)
  cost_blockage_total <- rep(0, n_agents)
  cost_conflict_total <- 0
  
  # Dynamic priorities increase until an agent completes a task.
  priority_age <- rep(0, n_agents)
  ComputingTime_track <- numeric(0)
  planning_failure_total <- 0
  
  # Initial sensing scan, matching the original simulation workflow.
  for(i in seq_len(n_agents)){
    obs <- update_agent_observation(
      loc_i = loc_current[i],
      vertex_df = vertex_df,
      p_vec = prob_df[, i],
      task_vec = task_df[, i],
      task_global = task_global,
      alpha_0 = a0[i], beta_0 = b0[i],
      alpha_1 = a1[i], beta_1 = b1[i],
      theta_0_true = theta_0_true,
      theta_1_true = theta_1_true,
      nei_range = nei_range
    )
    
    prob_df[, i] <- obs$prob
    task_df[, i] <- obs$task
    a0[i] <- obs$alpha_0; b0[i] <- obs$beta_0
    a1[i] <- obs$alpha_1; b1[i] <- obs$beta_1
  }
  
  step <- 0
  while(any(task_global == 1) && step < max_steps){
    start_time <- Sys.time()
    step <- step + 1
    task_before_move <- task_global
    loc_before_move <- loc_current
    
    plan <- pibt_plan_step(
      graph_i = graph,
      loc_all = loc_current,
      task_df = task_df,
      prob_df = prob_df,
      priority_age = priority_age,
      graph_cache = graph_cache
    )
    planning_failure_total <- planning_failure_total +
      sum(plan$planning_failure)
    
    execution <- execute_pibt_moves(
      graph_i = graph,
      loc_all = loc_current,
      planned_next = plan$next_vertex,
      status_true = vertex_df$status_true
    )
    
    # A directly blocked attempt reveals the destination to that agent.
    blocked_agents <- which(execution$blocked_attempt)
    if(length(blocked_agents) > 0){
      for(i in blocked_agents){
        attempted_vertex <- plan$next_vertex[i]
        prob_df[attempted_vertex, i] <- 1
        cost_blockage_total[i] <- cost_blockage_total[i] + lambda_1
      }
    }
    
    loc_current <- execution$actual_next
    cost_edge_total <- cost_edge_total + execution$edge_cost
    
    # A successful move reveals the entered vertex as traversable to that agent
    # (same rule as the proposed method).
    moved_agents <- which(loc_current != loc_before_move)
    for(i in moved_agents){
      prob_df[loc_current[i], i] <- 0
    }
    
    # Charge active voluntary waits and blockage.
    # Direct blockage attempts pay lambda1.
    cost_edge_total <- cost_edge_total + active_wait_cost(
      loc_before = loc_before_move,
      loc_after = loc_current,
      target = plan$target,
      blocked_attempt = execution$blocked_attempt,
      unit_cost = 1
    )
    
    # Complete every task occupied after execution.
    task_global[unique(loc_current)] <- 0
    
    # Update paths and the task belief of the agent that reached the vertex.
    for(i in seq_len(n_agents)){
      path_record[[i]] <- c(path_record[[i]], loc_current[i])
      task_df[loc_current[i], i] <- 0
    }
    
    path_df_step <- as.data.frame(rbind(loc_before_move, loc_current))
    cost_conflict_total <- cost_conflict_total +
      Alg_agent_conflict(path_df_step, lambda_2)
    
    # Reset priority after completing a task, otherwise increase waiting age.
    completed_task <- task_before_move[loc_current] == 1
    priority_age <- ifelse(completed_task, 0, priority_age + 1)
    
    # Local sensing and task information update after movement.
    for(i in seq_len(n_agents)){
      obs <- update_agent_observation(
        loc_i = loc_current[i],
        vertex_df = vertex_df,
        p_vec = prob_df[, i],
        task_vec = task_df[, i],
        task_global = task_global,
        alpha_0 = a0[i], beta_0 = b0[i],
        alpha_1 = a1[i], beta_1 = b1[i],
        theta_0_true = theta_0_true,
        theta_1_true = theta_1_true,
        nei_range = nei_range
      )
      
      prob_df[, i] <- obs$prob
      task_df[, i] <- obs$task
      a0[i] <- obs$alpha_0; b0[i] <- obs$beta_0
      a1[i] <- obs$alpha_1; b1[i] <- obs$beta_1
    }
    
    end_time <- Sys.time()
    ComputingTime_track <- c(
      ComputingTime_track,
      as.numeric(difftime(end_time, start_time, units = "secs"))
    )
  }
  
  list(
    loc_final = loc_current,
    path_record = path_record,
    n_step = step,
    cost_edge_per_agent = cost_edge_total,
    cost_blockage_per_agent = cost_blockage_total,
    cost_conflict_agent = cost_conflict_total,
    ComputingTime = ComputingTime_track,
    completed = !any(task_global == 1),
    task_global = task_global,
    planning_failure_total = planning_failure_total
  )
}

#---------------------------------------------------------------
# SIMULATION SETTINGS
#
# This script implements the Priority Inheritance with Backtracking (PIBT) baseline
# adapted to the same simulation environment used for the proposed algorithm.
# The following simulation runs 8x8, 3 agents, 4 tasks.
#
# The PIBT functions above are shared across all settings.
#
# Main experimental settings:
#           Grid    Agents  Tasks  nei_range
# G8_L      8x8        3      4        4
# G8_D      8x8        4      6        4
# G16_L    16x16       4      6        8
# G16_D    16x16       5     10        8
#
# Common parameters:
# lambda_1 = 3, lambda_2 = 5
# theta_0_true = 0.2, theta_1_true = 0.8
# Beta priors: (alpha_0, beta_0) = (2, 4)
#              (alpha_1, beta_1) = (4, 2)
#
# S1: 50 instances with distinct nearby starting locations
# S2: 50 instances allowing shared starting locations
#
# To run another setting, change the environment RDS file,
# observation range, and output filename.
#---------------------------------------------------------------

######------ SIMULATION START ------######
record_metric <- data.frame(
  "Step" = rep(NA, 100),
  "CostEdge" = rep(NA, 100),
  "CostBlock" = rep(NA, 100),
  "CostConflict" = rep(NA, 100),
  "Time" = rep(NA, 100),
  "Completed" = rep(NA, 100),
  "Remaining" = rep(NA, 100)
)

environments <- readRDS("G8_S1_environments_100.rds")
set.seed(2028)


for(graph_index in 1:50){
  
  print(graph_index)
  env <- environments[[graph_index]]
  
  graph       <- env$graph
  vertex_df   <- env$vertex_df
  prob_df     <- env$prob_df
  prob_df[prob_df > 0] <- 0.5
  
  task_df     <- env$task_df
  task_global <- env$task_global
  loc_all     <- env$loc_all
  
  alpha_0 <- 2; beta_0 <- 4
  alpha_1 <- 4; beta_1 <- 2
  theta_0_true <- 0.2; theta_1_true <- 0.8
  
  nei_range <- 4
  lambda_1 <- 3
  lambda_2 <- 5
  
  OUTPUT <- Alg_PIBT(
    graph = graph,
    vertex_df = vertex_df,
    prob_df = prob_df,
    task_df = task_df,
    task_global = task_global,
    alpha_0 = alpha_0, beta_0 = beta_0,
    alpha_1 = alpha_1, beta_1 = beta_1,
    theta_0_true = theta_0_true,
    theta_1_true = theta_1_true,
    nei_range = nei_range,
    loc_all = loc_all,
    lambda_1 = lambda_1,
    lambda_2 = lambda_2,
    max_steps = 1000
  )
  
  record_metric$Step[graph_index] <- OUTPUT$n_step
  record_metric$CostEdge[graph_index] <- sum(OUTPUT$cost_edge_per_agent)
  record_metric$CostBlock[graph_index] <- sum(OUTPUT$cost_blockage_per_agent)
  record_metric$CostConflict[graph_index] <- sum(OUTPUT$cost_conflict_agent)
  record_metric$Time[graph_index] <- if(length(OUTPUT$ComputingTime) > 0){
    mean(OUTPUT$ComputingTime)
  } else {
    0
  }
  record_metric$Completed[graph_index] <- OUTPUT$completed
  record_metric$Remaining[graph_index] <- sum(OUTPUT$task_global == 1)
  
  write.table(
    record_metric,
    "G8_S1_PIBT.txt",
    sep = "\t",
    row.names = FALSE,
    col.names = TRUE
  )
}


######------ SIMULATION START ------######
record_metric <- data.frame(
  "Step" = rep(NA, 100),
  "CostEdge" = rep(NA, 100),
  "CostBlock" = rep(NA, 100),
  "CostConflict" = rep(NA, 100),
  "Time" = rep(NA, 100),
  "Completed" = rep(NA, 100),
  "Remaining" = rep(NA, 100)
)

environments <- readRDS("G8_S2_environments_100.rds")
set.seed(2028)

for(graph_index in 1:50){
  
  print(graph_index)
  env <- environments[[graph_index]]
  
  graph       <- env$graph
  vertex_df   <- env$vertex_df
  prob_df     <- env$prob_df
  prob_df[prob_df > 0] <- 0.5
  
  task_df     <- env$task_df
  task_global <- env$task_global
  loc_all     <- env$loc_all
  
  alpha_0 <- 2; beta_0 <- 4
  alpha_1 <- 4; beta_1 <- 2
  theta_0_true <- 0.2; theta_1_true <- 0.8
  
  nei_range <- 4
  lambda_1 <- 3
  lambda_2 <- 5
  
  OUTPUT <- Alg_PIBT(
    graph = graph,
    vertex_df = vertex_df,
    prob_df = prob_df,
    task_df = task_df,
    task_global = task_global,
    alpha_0 = alpha_0, beta_0 = beta_0,
    alpha_1 = alpha_1, beta_1 = beta_1,
    theta_0_true = theta_0_true,
    theta_1_true = theta_1_true,
    nei_range = nei_range,
    loc_all = loc_all,
    lambda_1 = lambda_1,
    lambda_2 = lambda_2,
    max_steps = 1000
  )
  
  record_metric$Step[graph_index] <- OUTPUT$n_step
  record_metric$CostEdge[graph_index] <- sum(OUTPUT$cost_edge_per_agent)
  record_metric$CostBlock[graph_index] <- sum(OUTPUT$cost_blockage_per_agent)
  record_metric$CostConflict[graph_index] <- sum(OUTPUT$cost_conflict_agent)
  record_metric$Time[graph_index] <- if(length(OUTPUT$ComputingTime) > 0){
    mean(OUTPUT$ComputingTime)
  } else {
    0
  }
  record_metric$Completed[graph_index] <- OUTPUT$completed
  record_metric$Remaining[graph_index] <- sum(OUTPUT$task_global == 1)
  
  write.table(
    record_metric,
    "G8_S2_PIBT.txt",
    sep = "\t",
    row.names = FALSE,
    col.names = TRUE
  )
}
