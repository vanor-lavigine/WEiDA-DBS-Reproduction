# 三帧 BOLD-HMM · ΦID v1.0

| model      | scope    |   pairs |   scans |   mean_FO |   runs |   mean_dwell_s |    sts |     rtr |   total_MI |   gaussian_flag_fraction |   ess_median |
|:-----------|:---------|--------:|--------:|----------:|-------:|---------------:|-------:|--------:|-----------:|-------------------------:|-------------:|
| threeframe | global   |   11081 |      63 |  nan      |      0 |         nan    | 0.7263 | 0.01666 |     0.8787 |                   0.4609 |        55.26 |
| threeframe | state_S1 |    1723 |      15 |    0.1627 |     88 |          44.48 | 0.6684 | 0.02441 |     0.9586 |                   0.5711 |        21.35 |
| threeframe | state_S2 |    2600 |      24 |    0.2358 |    120 |          49.44 | 0.67   | 0.02496 |     0.9517 |                   0.5188 |        21.68 |
| threeframe | state_S3 |    4821 |      41 |    0.438  |    208 |          58.75 | 0.6768 | 0.02335 |     0.9187 |                   0.4489 |        30.09 |
| threeframe | state_S4 |    1668 |      17 |    0.1635 |     95 |          46.94 | 0.6573 | 0.02573 |     0.9649 |                   0.5961 |        18.78 |

FO、驻留为扫描描述均值。全局与状态的协同、冗余和总互信息为合格扫描等权估计。主要脑区对如下（群体空间图先在人内平均各合格条件，再跨人平均）。

| model      | scope    | metric   |   rank | i                 | j                    |   nats |
|:-----------|:---------|:---------|-------:|:------------------|:---------------------|-------:|
| threeframe | global   | sts      |      1 | Cingulum_Post_L   | SupraMarginal_R      | 0.7635 |
| threeframe | state_S1 | sts      |      1 | Angular_R         | Precuneus_L          | 0.7932 |
| threeframe | state_S2 | sts      |      1 | Precuneus_L       | Temporal_Inf_L       | 0.7657 |
| threeframe | state_S3 | sts      |      1 | Frontal_Mid_Orb_R | Temporal_Pole_Sup_R  | 0.7479 |
| threeframe | state_S4 | sts      |      1 | Occipital_Sup_L   | Paracentral_Lobule_R | 0.7622 |

转移审计如下；没有单次扫描的单方向达到 40 对。

| scope          |   pairs |   max_per_scan |   eligible |
|:---------------|--------:|---------------:|-----------:|
| transition_1_2 |      18 |              3 |          0 |
| transition_1_3 |      31 |              3 |          0 |
| transition_1_4 |      15 |              1 |          0 |
| transition_2_1 |      16 |              3 |          0 |
| transition_2_3 |      33 |              4 |          0 |
| transition_2_4 |      28 |              5 |          0 |
| transition_3_1 |      20 |              3 |          0 |
| transition_3_2 |      30 |              4 |          0 |
| transition_3_4 |      17 |              3 |          0 |
| transition_4_1 |      15 |              2 |          0 |
| transition_4_2 |      24 |              4 |          0 |
| transition_4_3 |      22 |              3 |          0 |

前后半段空间秩相关（每半段至少 40 对）。

| model      | atom   |   n |   median_rho |
|:-----------|:-------|----:|-------------:|
| threeframe | rts    |  49 |      0.06796 |
| threeframe | str    |  49 |      0.06774 |
| threeframe | yty    |  49 |      0.06763 |
| threeframe | xtx    |  49 |      0.0674  |
| threeframe | sty    |  49 |      0.05629 |
| threeframe | xts    |  49 |      0.05573 |
| threeframe | stx    |  49 |      0.05419 |
| threeframe | yts    |  49 |      0.04987 |
| threeframe | sts    |  49 |      0.04057 |
| threeframe | rtr    |  49 |      0.03849 |
| threeframe | ytx    |  49 |      0.01934 |
| threeframe | ytr    |  49 |      0.01932 |
| threeframe | rty    |  49 |      0.01897 |
| threeframe | xtr    |  49 |      0.01893 |
| threeframe | rtx    |  49 |      0.01881 |
| threeframe | xty    |  49 |      0.01641 |