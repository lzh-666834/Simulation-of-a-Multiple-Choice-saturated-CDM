


# tips : 调试完成后需将所有的y[ , ] %% 2 == c %% 2改为y[ , ] == c以及各个theta_a0的先验分布。

satu_dcm_vb_mc <- function(Y, Q, dj_vec, max_it = 500, epsilon = 1e-5) {
  I <- dim(Y)[1]  # 学生人数
  J <- dim(Y)[2]  # 题目数
  K <- ncol(Q)    # 属性数量
  L <- 2^K        # 属性模式数量（2^K种可能的属性掌握组合）
  
  not_zero_q <- apply(Q, 1, function(x) which(x != 0))  # 每题非零属性索引
  # print(not_zero_q)
  A <- as.matrix(expand.grid(lapply(1:K, function(x) 0:1)))  # 构建所有可能属性组合矩阵（2^K × K）
  
  # 提取每题的属性子矩阵及其唯一组合编码
  A_j <- lapply(not_zero_q, function(x) A[, x, drop = FALSE])
  A_red <- lapply(A_j, function(x) apply(x, 1, paste0, collapse = ""))
  A_red_uni <- lapply(A_j, function(x) unique(apply(x, 1, paste0, collapse = "")))
  
  # # 正确构建G矩阵，H_j × L 维度
  # G_j <- lapply(1:J, function(j) {
  #   patterns <- A_red[[j]]  # 长度L的属性模式编码
  #   unique_patterns <- A_red_uni[[j]]  # H_j种唯一组合
  #   G_matrix <- sapply(unique_patterns, function(pat) as.integer(patterns == pat))  # L × H_j
  #   t(G_matrix)  # 转置为 H_j × L
  # })
  # 构建G矩阵列表，表示属性模式到题目属性组合的映射关系
  G_j <- lapply(1:J, function(j) {
    t(sapply(A_red_uni[[j]], function(x) x == A_red[[j]])) * 1
  })
  #print(G_j)
  
  # att_pat <- apply(A, 1, paste0, collapse = "")  # 属性组合字符串
  # #print(att_pat)
  # for (j in 1:J) colnames(G_j[[j]]) <- att_pat  # 为每个G矩阵列命名
  # #print(G_j)
  # 给G矩阵列命名（属性模式字符串）
  att_pat <- apply(A, 1, paste0, collapse = "")
  for (j in 1:J) colnames(G_j[[j]]) <- att_pat
  #print(G_j)# so we get the set of G-matrix
  
  delta_0 <- rep(1, L)  # π的先验参数，Dirichlet(1,...,1)，弱信息先验
  
  # 计算每题的属性数量，并设定弱信息先验的超参数theta_a0
  number_of_attributes <- lapply(A_red_uni, function(x) {
    sapply(strsplit(x, ""), function(y) sum(as.numeric(y)))
  })
  # theta先验: 与论文simulation 1一样的先验
  A_0_hyperparam <- seq(1 + epsilon, 2, length.out = max(unlist(number_of_attributes)) + 1)
  B_0_hyperparam <- seq(2, 1 + epsilon, length.out = max(unlist(number_of_attributes)) + 1)
  theta_a0 <- lapply(1:J, function(j) {
    Hj <- length(A_red_uni[[j]])
    dj <- dj_vec[j]
    #matrix(1, nrow = Hj, ncol = dj)
    temp = matrix(NA, nrow = Hj, ncol = dj)
    for (c in 1:dj){
      if (c == 1){
        temp[, c] = A_0_hyperparam[number_of_attributes[[j]]+1]
      }else{
        temp[, c] = B_0_hyperparam[number_of_attributes[[j]]+1]
      }
    }
    temp
  })
  
  # print('theta_a0 = ')
  # print(theta_a0)
  
  r_il <- matrix(1 / L, nrow = I, ncol = L)  # 初始化学生属性模式责任概率（均匀）
  #print(r_il)
  
  # 定义ELBO计算函数，用于收敛监控
  compute_elbo <- function(Y, G_j, delta_ast, delta_0, theta_ast, theta_a0, r_il, E_log_pi, E_log_theta, dj_vec) {
    tmp1 <- 0 #似然项
    for (j in 1:length(G_j)) {
      dj <- dj_vec[j]
      for (c in 1:dj){
        tmp1 <- tmp1 + sum((((Y[, j] == c) %*% t(E_log_theta[[j]][, c, drop = FALSE])) %*% G_j[[j]]) * r_il)
      }
    }
    
    tmp2 <- sum(r_il * (matrix(E_log_pi, nrow = I, ncol = L, byrow = TRUE) - log(r_il)))
    
    tmp3 <- sum(lgamma(delta_ast)) - lgamma(sum(delta_ast)) -
      (sum(lgamma(delta_0)) - lgamma(sum(delta_0))) +
      sum((delta_0 - delta_ast) * E_log_pi)  # π的KL散度
    
    tmp4 <- 0  # θ的KL散度
    for (j in 1:length(G_j)) {
      Hj <- nrow(theta_ast[[j]])
      dj <- dj_vec[j]
      for (h in 1:Hj) {
        a_ast <- theta_ast[[j]][h, ]
        a0 <- theta_a0[[j]][h, ]
        
        log_B_ast <- sum(lgamma(a_ast)) - lgamma(sum(a_ast))
        log_B_0   <- sum(lgamma(a0)) - lgamma(sum(a0))
        
        tmp4 <- tmp4 + log_B_ast - log_B_0 +
          sum((a0 - a_ast) * E_log_theta[[j]][h, ])
      }
    }
    # print('tmp = ')
    # print(c(tmp1, tmp2, tmp3, tmp4))
    elbo = tmp1 + tmp2 + tmp3 + tmp4  # ELBO合计
    c(elbo = elbo, tmp1 = tmp1, tmp2 = tmp2, tmp3 = tmp3, tmp4 = tmp4)
  }
  
  l_lb <- numeric(max_it + 1)  # 存储每轮ELBO
  l_lb[1] <- -Inf
  
  metrics <- matrix(NA, nrow = max_it, ncol = 5)    #用于存储elbo及其各组分的矩阵
  colnames(metrics) <- c("ELBO", "tmp1", "tmp2", "tmp3", "tmp4")
  
  # 主循环：变分推断
  for (m in 1:max_it) {
    # π的后验更新
    delta_ast <- colSums(r_il) + delta_0  
    # print("delta_ast = ")
    # print(delta_ast)
    
    # θ的后验更新（Dirichlet）
    theta_ast <- lapply(1:J, function(j) {
      Hj <- nrow(G_j[[j]])
      dj <- dj_vec[j]
      temp <- matrix(0, nrow = Hj, ncol = dj)
      for (c in 1:dj){
        temp[, c] = G_j[[j]] %*% t(r_il) %*% (Y[, j] == c) + theta_a0[[j]][, c]
      }
      temp
    })
    # print('theta_ast = ')
    # print(theta_ast)
    
    E_log_pi <- digamma(delta_ast) - digamma(sum(delta_ast))  # E[log π]
    # print('E_log_pi = ')
    # print(E_log_pi)
    
    # 计算E[log θ]
    E_log_theta <- lapply(1:J, function(j) {
      row_sums <- rowSums(theta_ast[[j]])
      digamma(theta_ast[[j]]) - matrix(digamma(row_sums), nrow = nrow(G_j[[j]]), ncol = dj_vec[j])
    })
    # print('E_log_theta = ')
    # print(E_log_theta)
    
    temp <- matrix(0, nrow = L, ncol = I)  # 初始化 log ρ_il：L × I
    for (j in 1:J){
      dj = dj_vec[j]
      for (c in 1:dj){
        temp = temp + t(G_j[[j]]) %*% E_log_theta[[j]][, c, drop = FALSE] %*% t(Y[, j] == c)
      }
    }
    log_rho_il = t(temp) + matrix(E_log_pi, nrow = I, ncol = L, byrow = TRUE)
    
    
    # print('log_rho_il')
    # print(log_rho_il)
    r_il <- exp(log_rho_il)
    r_il <- r_il / rep(rowSums(r_il), nrow = I, ncol = L, byrow = FALSE)  # 归一化
    # print('r_il = ')
    # print(r_il)
    
    metrics[m, ] <- compute_elbo(Y, G_j, delta_ast, delta_0, theta_ast, theta_a0, r_il, E_log_pi, E_log_theta, dj_vec)  # ELBO记录
    l_lb[m + 1] <- metrics[m, "ELBO"]
    # print('l_lb = ')
    # print(l_lb[m + 1])
    if (abs(l_lb[m] - l_lb[m + 1]) < epsilon) break  # 收敛判断
  }
  
  pi_est <- delta_ast / sum(delta_ast)  # π的期望估计
  pi_sd <- sqrt(delta_ast * (sum(delta_ast) - delta_ast) / (sum(delta_ast)^2 * (sum(delta_ast) + 1)))  # π的标准差
  
  theta_est <- lapply(theta_ast, function(mat) mat / rowSums(mat))  # θ的期望估计（归一化）
  
  for (j in 1:J) {
    rownames(theta_est[[j]]) <- A_red_uni[[j]]
  }
  
  # matplot(1:m, metrics[1:m, ], type = "l", lty = 1, lwd = 2,
  #         col = 1:5, xlab = "迭代次数", ylab = "值", main = "ELBO与tmp1~4变化曲线")
  # legend("bottomright", legend = colnames(metrics), col = 1:5, lty = 1, lwd = 2)
  
  
  list(
    theta_est = theta_est,  # θ估计
    pi_est = pi_est,        # π估计
    pi_sd = pi_sd,          # π标准差
    r_il = r_il,            # 学生属性后验
    A = A,                  # 属性组合矩阵
    G_j = G_j,              # G矩阵（H_j × L）
    delta_ast = delta_ast,  # π后验参数
    theta_ast = theta_ast,  # θ后验参数
    l_lb = l_lb[2:(m + 1)], # ELBO轨迹
    att_pat_est = A[apply(r_il, 1, which.max), ]  # 学生最可能属性模式
  )
}



## simulation

# 模拟参数设置

library(GDINA)
library(MASS)

I <- 1000
J <- 30
rho <- 0.5
K <- 5
L <- 2^K
dj_vec <- rep(2, J)
T <- 1
epsilon <- 1e-5

# 直接用sim30GDINA里的Q
Q <-as.matrix(sim30GDINA$simQ)

# 构建 A 矩阵
A <- as.matrix(expand.grid(lapply(1:K, function(x) 0:1)))
A_j <- lapply(apply(Q, 1, function(x) which(x != 0)), function(x) A[, x, drop = FALSE])
A_red <- lapply(A_j, function(x) apply(x, 1, paste0, collapse = ""))
A_red_uni <- lapply(A_j, function(x) unique(apply(x, 1, paste0, collapse = "")))
# 计算每题的属性数量
number_of_attributes <- lapply(A_red_uni, function(x) {
  sapply(strsplit(x, ""), function(y) sum(as.numeric(y)))
})

# 构建 G_j（属性模式与题目属性组合映射）
G_j <- lapply(1:J, function(j) {
  t(sapply(A_red_uni[[j]], function(x) x == A_red[[j]])) * 1
})
# 给G矩阵行列命名（属性模式字符串）
att_pat <- apply(A, 1, paste0, collapse = "")
for (j in 1:J) colnames(G_j[[j]]) <- att_pat
rownames(G_j[[j]]) <- A_red_uni[[j]]

# theta_true_dina也是sim30GDINA中的
theta_true_dina <- sim30GDINA$simItempar
theta_true <- lapply(seq_along(theta_true_dina), function(j){
  Hj <- 2^sum(Q[j, ] != 0)
  dj <- dj_vec[j]
  theta_j <- matrix(0, nrow = Hj, ncol = dj)
  theta_j[, 1] <- theta_true_dina[[j]]
  theta_j[, 2] <- 1 - theta_j[, 1]
  theta_j
})

# 存储结果
theta_est_list <- vector("list", T)

# 开始记录时间
start_time <- Sys.time()
# 存储每次satu_dcm_vb_mc函数运行时间
run_times <- numeric(T)

# simulation主循环
for (t in 1:T){
  set.seed(42 + t)
  #生成attribute masterty patterns
  # ---- 1. 构造属性协方差矩阵 Σ ----
  Sigma <- matrix(rho, K, K)
  diag(Sigma) <- 1
  
  # ---- 2. 生成连续属性值，并二值化为掌握模式 ----
  tilde_alpha <- mvrnorm(n = I, mu = rep(0, K), Sigma = Sigma)
  alpha_mat <- ifelse(tilde_alpha > 0, 1, 0)
  
  # 给每个学生分配属性模式编号
  z_il <- apply(alpha_mat, 1, function(row) {
    bin <- paste0(row, collapse = "")
    which(apply(A, 1, paste0, collapse = "") == bin)
  })
  
  # 生成答题数据
  Y <- matrix(0, nrow = I, ncol = J)
  for (i in 1:I) {
    for (j in 1:J) {
      g_idx <- which(G_j[[j]][, z_il[i]] == 1)
      prob <- theta_true[[j]][g_idx, ]
      Y[i, j] <- sample(1:2, size = 1, prob = prob)
    }
  }
  
  #VB method
  time_t1 <- Sys.time()
  result <- satu_dcm_vb_mc(Y, Q, dj_vec)
  time_t2 <- Sys.time()
  run_times[t] <- as.numeric(difftime(time_t2, time_t1, units = "secs"))
  
  # 记录 θ 估计
  theta_est_list[[t]] <- result$theta_est
}

# 打印satu_dcm_vb_mc函数平均运行时间
print(paste("每轮平均运行时间：", round(mean(run_times), 3), "秒"))

# 结束记录时间
end_time <- Sys.time()
total_time <- difftime(end_time, start_time, units = "secs")
print(paste("总运行时间:", round((total_time), 3), "秒"))

# --- θ 的 Bias 和 RMSE：逐个 θ 输出 ---
theta_bias_full_list <- list()
theta_rmse_full_list <- list()

for (j in 1:J) {
  Hj <- nrow(theta_true[[j]])
  dj <- ncol(theta_true[[j]])
  num_params <- Hj * dj
  
  temp_theta <- matrix(NA, nrow = T, ncol = num_params)
  
  for (t in 1:T) {
    temp_theta[t, ] <- as.vector(theta_est_list[[t]][[j]])  #将第t次模拟的第j题的theta估计转为向量
  }
  
  true_theta_vec <- as.vector(theta_true[[j]])
  
  bias_j <- colMeans(temp_theta) - true_theta_vec
  rmse_j <- sqrt(colMeans((temp_theta - matrix(true_theta_vec, nrow = T, ncol = num_params, byrow = TRUE))^2))
  
  theta_bias_full_list[[j]] <- matrix(bias_j, nrow = Hj, ncol = dj, byrow = FALSE)
  theta_rmse_full_list[[j]] <- matrix(rmse_j, nrow = Hj, ncol = dj, byrow = FALSE)
  
  # # 打印每题 θ 的 Bias 和 RMSE
  # cat(sprintf("题目 %d:\n", j))
  # cat("θ Bias:\n")
  # print(round(theta_bias_full_list[[j]], 4))
  # cat("θ RMSE:\n")
  # print(round(theta_rmse_full_list[[j]], 4))
}

# theta_bias_full_list 和 theta_rmse_full_list 即为完整结果，可用于后续分析或保存

## Figure

# 热力图绘图函数
plot_theta_heatmaps <- function(theta_list, A_red_uni, title_prefix = "Bias", row_n = 2, col_n = 2, scale = 1, digits = 4) {
  num_plots <- row_n * col_n
  num_figs <- ceiling(length(theta_list) / num_plots)
  
  # 蓝色调色板
  blues <- colorRampPalette(c("white", "#DCEFFF", "#A7C7FF", "#5A9BD4"))  # 淡蓝色系
  
  
  for (fig in 1:num_figs) {
    par(mfrow = c(row_n, col_n), mar = c(4, 4, 3, 2))
    start_idx <- (fig - 1) * num_plots + 1
    end_idx <- min(fig * num_plots, length(theta_list))
    
    for (j in start_idx:end_idx) {
      theta_mat <- theta_list[[j]] * scale
      nr <- nrow(theta_mat)
      nc <- ncol(theta_mat)
      y_labels <- rev(A_red_uni[[j]])
      
      image(
        1:nc, 1:nr, t(theta_mat[nr:1, ]),
        axes = FALSE, col = blues(100),
        main = paste(title_prefix, "- Item", j),
        xlab = "Options", ylab = "Mastery Pattern"
      )
      
      axis(1, at = 1:nc, labels = paste0("Opt", 1:nc))
      axis(2, at = 1:nr, labels = y_labels)
      box()
      
      for (r in 1:nr) {
        for (c in 1:nc) {
          val <- round(theta_mat[r, c], digits = digits)
          text(c, nr - r + 1, labels = format(val, nsmall = digits), cex = 0.8)
        }
      }
    }
  }
}

# 保存 Bias 热力图
pdf("theta_bias_heatmaps.pdf", width = 10, height = 8)  # 可调宽高
plot_theta_heatmaps(theta_bias_full_list, A_red_uni, title_prefix = "Bias", row_n = 2, col_n = 2, scale = 1000)
dev.off()

# 保存 RMSE 热力图
pdf("theta_rmse_heatmaps.pdf", width = 10, height = 8)
plot_theta_heatmaps(theta_rmse_full_list, A_red_uni, title_prefix = "RMSE", row_n = 2, col_n = 2, scale = 1000)
dev.off()






