# 06_Group_Statistics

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