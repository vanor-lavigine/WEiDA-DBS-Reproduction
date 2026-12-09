# BOLD_HMM_PhiID_Main_Report

本实验检验两区 BOLD 从前一 TR 到当前 TR 的信息如何持续、传递或重组，以及这种结构是否随 DBS 条件和运动改善而变化。两套冻结 HMM 均完成计算。全脑平均信息指标未检出经 Holm 校正的 ON−OFF 或 OFF−HC 差异，运动改善也未见通过校正的关联。脑区对层面出现少数 OFF−HC 差异，跨模型的位置不同，且对小样本推断方法敏感。

## 输入、时间与方法

25 名 PD 配对 DBS ON/OFF，15 名 HC，共 65 次扫描。单帧为 11,900×78，三帧为 11,323×234，后者的状态属于中心 TR。两套模型的 ΦID 都在原始 AAL78 实值 BOLD 上测量滞后一个 TR（2.1 秒）的信息。单帧、三帧全局时间配对分别有 11,592、11,081 个。65/65 和 63/65 次扫描各自满足全局 40 对门槛。评分表中 21 人两次评估均符合严格同日标记；同日证据不保证同一访视时段。对应关系、模型 SHA 和所有 16 个原子的过去/现在含义见[输入审计](01_Input_Audit.md)、[时间对齐](02_Time_Alignment_Report.md)及[完整数学定义](03_PhiID_Methods.md)。

## 全局、状态维持与状态转移

| model       | scope    |   pairs |   scans |   mean_FO |   runs |   mean_dwell_s |    sts |     rtr |   total_MI |   gaussian_flag_fraction |   ess_median |
|:------------|:---------|--------:|--------:|----------:|-------:|---------------:|-------:|--------:|-----------:|-------------------------:|-------------:|
| singleframe | global   |   11592 |      65 |  nan      |      0 |         nan    | 0.7185 | 0.01661 |     0.8673 |                   0.4545 |        56.31 |
| singleframe | state_S1 |    2459 |      21 |    0.2394 |    171 |          39.74 | 0.6868 | 0.0222  |     0.9421 |                   0.5368 |        25.3  |
| singleframe | state_S2 |    2395 |      17 |    0.2225 |    333 |          20.94 | 0.6429 | 0.02511 |     0.886  |                   0.4496 |        20.03 |
| singleframe | state_S3 |    2864 |      23 |    0.2445 |    138 |          56.99 | 0.6925 | 0.02157 |     0.9268 |                   0.5328 |        26.88 |
| singleframe | state_S4 |    3331 |      28 |    0.2936 |    209 |          47.35 | 0.6994 | 0.02158 |     0.9395 |                   0.5333 |        25.37 |
| threeframe  | global   |   11081 |      63 |  nan      |      0 |         nan    | 0.7263 | 0.01666 |     0.8787 |                   0.4609 |        55.26 |
| threeframe  | state_S1 |    1723 |      15 |    0.1627 |     88 |          44.48 | 0.6684 | 0.02441 |     0.9586 |                   0.5711 |        21.35 |
| threeframe  | state_S2 |    2600 |      24 |    0.2358 |    120 |          49.44 | 0.67   | 0.02496 |     0.9517 |                   0.5188 |        21.68 |
| threeframe  | state_S3 |    4821 |      41 |    0.438  |    208 |          58.75 | 0.6768 | 0.02335 |     0.9187 |                   0.4489 |        30.09 |
| threeframe  | state_S4 |    1668 |      17 |    0.1635 |     95 |          46.94 | 0.6573 | 0.02573 |     0.9649 |                   0.5961 |        18.78 |

pairs 统计全部扫描；scans 统计实际达到门槛的扫描。状态间合格扫描集合、配对数量及精度均不同。两套模型各有 780 个扫描×定向转移范围，均未达到单扫描门槛。完整逐向计数见[单帧](04_SingleFrame_Report.md)和[三帧](05_ThreeFrame_Report.md)。

![四种状态的持续协同](../outputs/figures/State_sts.png)

下列为各状态描述性持续协同最大脑区对。分半稳定性以同一扫描状态的前后半段在 3,003 对上的空间 Spearman 衡量。数值最大的几个原子也只有很弱的空间复现性，无法据此指定稳定脑区标志。

| model       | scope    | metric   |   rank | i                 | j                    |   nats |
|:------------|:---------|:---------|-------:|:------------------|:---------------------|-------:|
| singleframe | global   | sts      |      1 | Frontal_Sup_Orb_L | Occipital_Inf_L      | 0.7606 |
| singleframe | state_S1 | sts      |      1 | Frontal_Sup_R     | Occipital_Sup_L      | 0.7726 |
| singleframe | state_S2 | sts      |      1 | Cuneus_L          | Paracentral_Lobule_R | 0.7287 |
| singleframe | state_S3 | sts      |      1 | Parietal_Inf_L    | Temporal_Inf_R       | 0.7684 |
| singleframe | state_S4 | sts      |      1 | Frontal_Sup_Orb_L | Occipital_Inf_L      | 0.7714 |
| threeframe  | global   | sts      |      1 | Cingulum_Post_L   | SupraMarginal_R      | 0.7635 |
| threeframe  | state_S1 | sts      |      1 | Angular_R         | Precuneus_L          | 0.7932 |
| threeframe  | state_S2 | sts      |      1 | Precuneus_L       | Temporal_Inf_L       | 0.7657 |
| threeframe  | state_S3 | sts      |      1 | Frontal_Mid_Orb_R | Temporal_Pole_Sup_R  | 0.7479 |
| threeframe  | state_S4 | sts      |      1 | Occipital_Sup_L   | Paracentral_Lobule_R | 0.7622 |

| model       | atom   |   n |   median_rho |
|:------------|:-------|----:|-------------:|
| singleframe | str    |  62 |      0.05987 |
| singleframe | xtx    |  62 |      0.05864 |
| singleframe | rts    |  62 |      0.05854 |
| threeframe  | rts    |  49 |      0.06796 |
| threeframe  | str    |  49 |      0.06774 |
| threeframe  | yty    |  49 |      0.06763 |

## 组间比较和临床关联

以人作为统计单位。每个模型、每个对比分别校正。扫描级、脑区对级检验结果如下。

| model       | contrast   | level   |   tested |   significant |
|:------------|:-----------|:--------|---------:|--------------:|
| singleframe | ON_OFF     | scan    |       57 |             0 |
| singleframe | ON_OFF     | _Edges  |   171075 |             0 |
| singleframe | OFF_HC     | scan    |       76 |             0 |
| singleframe | OFF_HC     | _Edges  |   228192 |             3 |
| threeframe  | ON_OFF     | scan    |       57 |             0 |
| threeframe  | ON_OFF     | _Edges  |   170586 |             0 |
| threeframe  | OFF_HC     | scan    |       76 |             0 |
| threeframe  | OFF_HC     | _Edges  |   228207 |             1 |

持续协同的患者内 ON−OFF 结果（量纲 nats，效应为配对标准化差值）：

| model       | state    |   n1 |   difference |   effect |        lo |        hi |        p |   q |
|:------------|:---------|-----:|-------------:|---------:|----------:|----------:|---------:|----:|
| singleframe | state_S1 |    4 |     0.03145  |   1.05   |  -0.01622 |   0.07912 |   0.1266 |   1 |
| singleframe | state_S2 |    1 | — | nan      | nan       | nan       | nan      | nan |
| singleframe | state_S3 |    5 |    -0.01293  |  -0.1868 |  -0.09889 |   0.07303 |   0.6976 |   1 |
| singleframe | state_S4 |    5 |    -0.008691 |  -0.2807 |  -0.04714 |   0.02975 |   0.5643 |   1 |
| threeframe  | state_S1 |    2 |     0.03017  | nan      | nan       | nan       | nan      | nan |
| threeframe  | state_S2 |    3 |    -0.009797 |  -0.2773 |  -0.09756 |   0.07796 |   0.6784 |   1 |
| threeframe  | state_S3 |    9 |     0.02182  |   0.2878 |  -0.03646 |   0.0801  |   0.4131 |   1 |
| threeframe  | state_S4 |    3 |     0.01229  |   0.1784 |  -0.1588  |   0.1834  |   0.7866 |   1 |

OFF−HC 中通过参数检验 Holm 校正的项及额外精确置换（exact_p 为未校正值）：

| model       | scope    | i                 | j              | atom   |   nOFF |   nHC |   difference |      lo |      hi |   effect |         p |         q |   exact_p |   allocations |
|:------------|:---------|:------------------|:---------------|:-------|-------:|------:|-------------:|--------:|--------:|---------:|----------:|----------:|----------:|--------------:|
| singleframe | state_S1 | Cingulum_Ant_L    | Cingulum_Mid_R | rtx    |     10 |     3 |      -0.351  | -0.3972 | -0.3048 |   -7.764 | 8.287e-09 | 0.001891  |  0.003497 |           286 |
| singleframe | state_S1 | Cingulum_Ant_L    | Cingulum_Mid_R | ytr    |     10 |     3 |      -0.351  | -0.3972 | -0.3048 |   -7.764 | 8.287e-09 | 0.001891  |  0.003497 |           286 |
| singleframe | state_S1 | Cingulum_Ant_L    | Cingulum_Mid_R | ytx    |     10 |     3 |       0.351  |  0.3048 |  0.3972 |    7.764 | 8.287e-09 | 0.001891  |  0.003497 |           286 |
| threeframe  | state_S2 | Frontal_Sup_Orb_R | Rectus_L       | ytr    |     11 |     3 |      -0.3255 | -0.3651 | -0.2859 |   -8.734 | 2.206e-09 | 0.0005034 |  0.002747 |           364 |

单帧三项位于同一脑区对，数值大小受同一分解约束；每项仅 3 名 HC，精确置换只有 286 或 364 种分组。其分辨率不足以支持与原脑区对家族相同的多重校正。这些位置在另一模型未重现。

运动改善为总分 OFF−ON，信息量变化为 ON−OFF。持续协同结果如下；全部可检验的总分及次要终点均无 Holm 显著项。

| model       | state    |   n |      rho |        p |   q |
|:------------|:---------|----:|---------:|---------:|----:|
| singleframe | state_S1 |   4 |  -0.4    |   0.7529 |   1 |
| singleframe | state_S2 |   1 | nan      | nan      | nan |
| singleframe | state_S3 |   5 |   0.1    |   0.9543 |   1 |
| singleframe | state_S4 |   5 |   0.3    |   0.6873 |   1 |
| threeframe  | state_S1 |   2 | nan      | nan      | nan |
| threeframe  | state_S2 |   3 |  -0.5    |   1      |   1 |
| threeframe  | state_S3 |   9 |   0.0251 |   0.9592 |   1 |
| threeframe  | state_S4 |   3 |   0.5    |   1      |   1 |

## Gaussian 假设与替代检验

四维协方差的数值检查均通过，所有合格脑区对的最大信息重构误差为 4.45×10⁻¹⁶ nats 以内。各状态扫描的多元峰度标记比例中位数约 45%–60%，高斯假设缺乏普遍支持。该 p 值受序列自相关影响，峰度仅覆盖偏离正态的一类情形。模型给出的是高斯近似下的动态信息。

在预设的 39 对脑区上，各条件、两模型的全局 sts 均高于独立相位替代均值。完整 480 项中没有通过 Holm 校正的结果。双侧 1,000 次检验可达到的最小原始 p 为 2/1001；Holm80 的第一项阈值是 0.000625，本设计对该家族无法给出校正后的显著发现。此结果既不能证明 DBS 特异性，也不能证明观测与替代信号无区别。

| model       | group   |   n |   observed |   null_mean |        p |      q |
|:------------|:--------|----:|-----------:|------------:|---------:|-------:|
| singleframe | ON      |  25 |     0.7161 |      0.6778 | 0.001998 | 0.1598 |
| threeframe  | ON      |  24 |     0.7269 |      0.7043 | 0.001998 | 0.1598 |
| singleframe | OFF     |  25 |     0.7242 |      0.7022 | 0.001998 | 0.1598 |
| threeframe  | OFF     |  24 |     0.7285 |      0.7146 | 0.001998 | 0.1598 |
| singleframe | HC      |  15 |     0.7193 |      0.7035 | 0.001998 | 0.1598 |
| threeframe  | HC      |  15 |     0.7261 |      0.7081 | 0.001998 | 0.1598 |

### 独立补充轮的置换分辨率

为使双侧检验的数值分辨率低于 Holm80 首项阈值，在首轮完成后另用独立随机流重复 4,000 次。两轮使用相同的 480 个预定检验、脑区对、原始标签和校正家族；两轮均单独保留。补充轮最小 p=2/4001。补充轮 250/480 项通过 Holm 校正，全局持续协同为 6/6 项。显著性针对保留单脑区功率谱的替代假设，不能直接归因于 DBS。逐项见 outputs/surrogate/independent_4000/Group_Null.csv。

| model       | group   |   n |   observed |   null_mean |         p |       q |
|:------------|:--------|----:|-----------:|------------:|----------:|--------:|
| singleframe | ON      |  25 |     0.7161 |      0.678  | 0.0004999 | 0.03999 |
| threeframe  | ON      |  24 |     0.7269 |      0.7044 | 0.0004999 | 0.03999 |
| singleframe | OFF     |  25 |     0.7242 |      0.7022 | 0.0004999 | 0.03999 |
| threeframe  | OFF     |  24 |     0.7285 |      0.7146 | 0.0004999 | 0.03999 |
| singleframe | HC      |  15 |     0.7193 |      0.7036 | 0.0004999 | 0.03999 |
| threeframe  | HC      |  15 |     0.7261 |      0.7081 | 0.0004999 | 0.03999 |

## 跨模型与后续工作

在共同有效中心用四状态后验相关做一对一最大和匹配；按被试整组自助重抽 500 次，bootstrap_match 表示保持该匹配的比例。

|   single |   three |   posterior_r |   bootstrap_match |
|---------:|--------:|--------------:|------------------:|
|        1 |       4 |       0.2142  |             0.556 |
|        2 |       3 |       0.3891  |             1     |
|        3 |       2 |       0.09719 |             0.956 |
|        4 |       1 |       0.09564 |             0.514 |

单帧重算时将标签限制在三帧中心，使用相同扫描、原始时钟和可用配对范围。维护状态进一步按各自标签筛选。表中空间相似度为逐扫描脑区对 Spearman 的中位数。

|   single |   three | metric   |   scans |   spatial_r_median |   single_mean |   three_mean |
|---------:|--------:|:---------|--------:|-------------------:|--------------:|-------------:|
|        0 |       0 | rtr      |      63 |             1      |       0.01666 |      0.01666 |
|        0 |       0 | sts      |      63 |             1      |       0.7263  |      0.7263  |
|        1 |       4 | rtr      |       8 |             0.3015 |       0.02014 |      0.02388 |
|        1 |       4 | sts      |       8 |             0.4444 |       0.7017  |      0.6736  |
|        2 |       3 | rtr      |      17 |             0.3252 |       0.02561 |      0.02151 |
|        2 |       3 | sts      |      17 |             0.4839 |       0.6482  |      0.6997  |
|        3 |       2 | rtr      |      11 |             0.2018 |       0.01875 |      0.02493 |
|        3 |       2 | sts      |      11 |             0.3753 |       0.7062  |      0.671   |
|        4 |       1 | rtr      |       8 |             0.3154 |       0.01759 |      0.02062 |
|        4 |       1 | sts      |       8 |             0.5289 |       0.7133  |      0.6824  |

全局同支持集的逐脑区对与逐原子结果一致，这是共同输入的校验。单帧 S2 对三帧 S3 的匹配最可重复；最高后验相关仍仅约 0.39。两模型对同一匹配状态均达标、且 ON 和 OFF 均达标的患者极少；不能据此判定两模型的临床效应等价。交集上的 OFF−HC、ON−OFF 和运动关联见 outputs/model_comparison/Matched_contrasts.csv 与 Matched_motor.csv。

|   single |   three |   n |
|---------:|--------:|----:|
|        0 |       0 |  24 |
|        1 |       4 |   2 |
|        2 |       3 |   1 |
|        3 |       2 |   0 |
|        4 |       1 |   1 |

共同时间范围的全局一致性不代表状态的一致性。三帧标签包含当前观测前后一帧的信息，因此状态内滞后依赖也受到窗口选择影响。固定标签、个体可用帧数不均、窄带 BOLD 和很少的临床配对均限制生物学解释。

相对相位扩展可先冻结同一批原始 TR 和头动边界，再把预设 ROI 对的相对相位按圆周变量处理。先用合成相位锁定、独立振荡及可控时滞验证估计器对相位环绕及相位替代的行为，再比较真实数据。跨模型关联和空间峰值应由独立数据复核。
