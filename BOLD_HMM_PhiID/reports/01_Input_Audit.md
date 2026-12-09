# 冻结输入审计

| model       |   seed | shape        | model_sha256                                                     | input_sha256                                                     | model_path                                                          | fit_sha256                                                       |
|:------------|-------:|:-------------|:-----------------------------------------------------------------|:-----------------------------------------------------------------|:--------------------------------------------------------------------|:-----------------------------------------------------------------|
| singleframe | 260804 | (11900, 78)  | 4d165afc9ebe1943cb0b73238b9c6ab9d0905b61909ee34eeadb8acca9514962 | f26e2ed7af83016d4ee40597e9ed46d72aa2417cddb72d54f3778a02f979c37d | WEiDA-TDE-HMM-Checkout\BOLD_SingleFrame_HMM\results\State_Model.npz | 7bc60f8c13bbb060a2198fb04c32d4c64312ec7de48d98a96fed847cf21d6c7e |
| threeframe  | 260805 | (11323, 234) | dcf1cb974b55a189130301de43649c639b437280acfa90d6c3db59a8e57b9d30 | 97d27d6452a04c3eca5efdb078ed1c7da566f24738049a0614bb922c505ca19b | STN-ThreeFrame-Checkout\BOLD_ThreeFrame_HMM\results\State_Model.npz | 135a564f57e1719ae96b3df1530f7ccdb5ddc5202989ef0159691d2e93b85fb5 |

65 次扫描、25 名配对患者及 15 名 HC。已核对原始数据 SHA、两套导出代码、模型协方差和均值、冻结清单及逐 TR 后验。训练入口均为对应模型目录的 run.py，主报告位于各自 reports。按临床表的原始字段汇总评分与扫描时间证据如下。

| on_visit_status                                | off_visit_status                               |   patients |
|:-----------------------------------------------|:-----------------------------------------------|-----------:|
| documented_visit_date_conflict                 | documented_visit_date_conflict                 |          2 |
| verified_identity_condition_visit              | verified_identity_condition_visit              |         22 |
| verified_identity_condition_visit_insufficient | verified_identity_condition_visit_insufficient |          1 |