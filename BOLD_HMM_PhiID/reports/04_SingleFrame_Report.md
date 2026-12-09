# 单帧 BOLD-HMM · ΦID v1.0

| model       | scope    |   pairs |   scans |   mean_FO |   runs |   mean_dwell_s |    sts |     rtr |   total_MI |   gaussian_flag_fraction |   ess_median |
|:------------|:---------|--------:|--------:|----------:|-------:|---------------:|-------:|--------:|-----------:|-------------------------:|-------------:|
| singleframe | global   |   11592 |      65 |  nan      |      0 |         nan    | 0.7185 | 0.01661 |     0.8673 |                   0.4545 |        56.31 |
| singleframe | state_S1 |    2459 |      21 |    0.2394 |    171 |          39.74 | 0.6868 | 0.0222  |     0.9421 |                   0.5368 |        25.3  |
| singleframe | state_S2 |    2395 |      17 |    0.2225 |    333 |          20.94 | 0.6429 | 0.02511 |     0.886  |                   0.4496 |        20.03 |
| singleframe | state_S3 |    2864 |      23 |    0.2445 |    138 |          56.99 | 0.6925 | 0.02157 |     0.9268 |                   0.5328 |        26.88 |
| singleframe | state_S4 |    3331 |      28 |    0.2936 |    209 |          47.35 | 0.6994 | 0.02158 |     0.9395 |                   0.5333 |        25.37 |

FO、驻留为扫描描述均值。全局与状态的协同、冗余和总互信息为合格扫描等权估计。主要脑区对如下（群体空间图先在人内平均各合格条件，再跨人平均）。

| model       | scope    | metric   |   rank | i                 | j                    |   nats |
|:------------|:---------|:---------|-------:|:------------------|:---------------------|-------:|
| singleframe | global   | sts      |      1 | Frontal_Sup_Orb_L | Occipital_Inf_L      | 0.7606 |
| singleframe | state_S1 | sts      |      1 | Frontal_Sup_R     | Occipital_Sup_L      | 0.7726 |
| singleframe | state_S2 | sts      |      1 | Cuneus_L          | Paracentral_Lobule_R | 0.7287 |
| singleframe | state_S3 | sts      |      1 | Parietal_Inf_L    | Temporal_Inf_R       | 0.7684 |
| singleframe | state_S4 | sts      |      1 | Frontal_Sup_Orb_L | Occipital_Inf_L      | 0.7714 |

转移审计如下；没有单次扫描的单方向达到 40 对。

| scope          |   pairs |   max_per_scan |   eligible |
|:---------------|--------:|---------------:|-----------:|
| transition_1_2 |      41 |              4 |          0 |
| transition_1_3 |      20 |              3 |          0 |
| transition_1_4 |      35 |              4 |          0 |
| transition_2_1 |      45 |              4 |          0 |
| transition_2_3 |      62 |              5 |          0 |
| transition_2_4 |      96 |              9 |          0 |
| transition_3_1 |      17 |              3 |          0 |
| transition_3_2 |      57 |              5 |          0 |
| transition_3_4 |      23 |              5 |          0 |
| transition_4_1 |      40 |              4 |          0 |
| transition_4_2 |      82 |              7 |          0 |
| transition_4_3 |      25 |              4 |          0 |

前后半段空间秩相关（每半段至少 40 对）。

| model       | atom   |   n |   median_rho |
|:------------|:-------|----:|-------------:|
| singleframe | str    |  62 |      0.05987 |
| singleframe | xtx    |  62 |      0.05864 |
| singleframe | rts    |  62 |      0.05854 |
| singleframe | yty    |  62 |      0.05457 |
| singleframe | stx    |  62 |      0.05044 |
| singleframe | yts    |  62 |      0.04488 |
| singleframe | sty    |  62 |      0.04391 |
| singleframe | rtr    |  62 |      0.04321 |
| singleframe | xts    |  62 |      0.04309 |
| singleframe | sts    |  62 |      0.03922 |
| singleframe | rty    |  62 |      0.02951 |
| singleframe | xtr    |  62 |      0.02946 |
| singleframe | xty    |  62 |      0.02731 |
| singleframe | rtx    |  62 |      0.02434 |
| singleframe | ytr    |  62 |      0.02427 |
| singleframe | ytx    |  62 |      0.02284 |