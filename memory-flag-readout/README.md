# memory-flag-readout · 能预测量子存储是否成功的标记，何时值得使用？

[中文稿](memory-flag-readout_V2_zh.pdf) · [English](memory-flag-readout_V2_en.pdf) · [中文源码](memory-flag-readout_V2_zh.tex) · [English source](memory-flag-readout_V2_en.tex) · [返回](../README.md)

一个量子比特沿 X 或 Z 轴编码正负号。接收者先选测量方式，可保留经典记录和最多一个剩余量子比特。存储后才获知编码轴和设备标记。每次都要猜正负号，包括存储失败的情形。

## 两个容易混淆的比较

1. **有标记与不看标记**。两轴等概率，存活时无失真，失败时替换为最大混态，误报和漏报均为 t，且条件分布固定。对于 0 ≤ t ≤ 1/2，当 t ≥ 12.773958…%（以正文精确式为准），所有存活率下标记的增量决策价值均为零。低于此值仅保证存在获益的工作点。可先在存活率 1/√2 处测试，再用定理 1 计算实际设备的工作点。
2. **分别设阈值与共用阈值**。这里用的是另一组参数。X 轴先验和存活率均为 0.8，存活时无失真，f = 0，g = 0.3。分开选择切点时成功率从 91.2975% 提高至 91.7329%，约增加 0.43539 个百分点。这是模型算例。

可识别的真空、纯态重置、各向异性衰减或随时长改变的标记误差都会改变适用条件。实验中还需要独立存活标签，不能用标记本身充当真值。

## Reproduce

Run python3 test.py from the repository root. To print all nine policies and the power calculation, run python3 memory-flag-readout/verify.py and compare with [checks.txt](checks.txt). No packages or data downloads are needed.

The script enumerates nine policy pairs, tests fixed reporting laws over a survival grid, and compares 1,000 generated cases against exhaustive binary action choices. It also checks the rising boundary at 201 points. The numerical checks share the disk reduction in the paper. They cannot independently prove the reduction from arbitrary instruments. The two V2 manuscripts use XeLaTeX with TikZ and, for Chinese, ctex and Fandol.
