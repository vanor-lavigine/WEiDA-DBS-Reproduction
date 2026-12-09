# 原始时间轴

主键为受试者、扫描、原始 TR。单帧 clock[:,1]+1 与 tr[valid] 一致；三帧 run.py 输出的 prev_tr、center_tr、next_tr 分别为 clock[:,1]+0、+1、+2。三块原始 BOLD 和单帧缓存逐数相等。两法均取同一标准化的原始 78 区 BOLD。全局分析也要求相邻两端均有该模型标签，使全局与状态分析使用同一支持集。

| model       |   labelled |   pairs |
|:------------|-----------:|--------:|
| singleframe |      11900 |   11592 |
| threeframe  |      11323 |   11081 |