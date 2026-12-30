# repeated-displacement-readout · 能否对同一个未知位移重复测量？

[英文研究稿](repeat_readout_boundaries_v2.pdf) · [TeX](repeat_readout_boundaries_v2.tex) · [预算明细](results/audit.csv) · [返回](../README.md)

若下一次读数来自同一个未知位移，平均可以压低独立读出噪声。若每次都换了位移，平均也会抹掉要识别的信号特征。一次调用使用一枚新探针。重复处理已经记录的电压不能增加调用次数。

## 三组数字的口径

固定两种已知分布、等先验、一种测量正交分量、β = 4.5，目标成功率为 2/3。每个事件使用相同的读出次数 m，独立事件数为 n，总调用量为 m × n。

| 计算 | 真空 | 8.54 dB 压缩 | 比值含义 |
|---|---:|---:|---|
| 每事件一次，成本区间 | 15,984,359–110,051,494 | 2,111–14,529 | 用前者下界除以后者上界，大于 1,100 |
| 每事件最多 128 次，近似规划 | 75 × 6 = 450 | 13 × 5 = 65 | 规划值约 6.92 |
| 同一上限，似然卷积搜索 | 89 × 5 = 445 | 13 × 5 = 65 | 数值最小成本比约 6.85 |

第一行是保守下界，第三行是受限策略下的数值估计。两者不能直接相除来声称优势下降了某个精确倍数。真空方案 445 次的成功率下估计仅比目标高约 0.000070。卷积区间仅覆盖分箱误差，浮点与截断误差未作严格认证。调用量未计入能耗、锁相、曝光和保持时间。没有证明自适应分配的全局最优性。

## Reproduce

Run the environment setup in the [root guide](../README.md). From the repository root, run python test.py --full. The test checks every cheaper common batch size at its largest affordable event count. Additional independent observations can be ignored, so this covers smaller counts as well.

| Output | Computation |
|---|---|
| [design.csv](results/design.csv) | Tables 1–2, planning values and affinity bounds |
| [audit.csv](results/audit.csv) | Table 3, FFT and affinity search |
| [check.csv](results/check.csv) and [validation.csv](results/validation.csv) | Direct simulation and null-only checks, seeds 5602 and 5603 |
| [blocks.csv](results/blocks.csv) | Table 4, held-out optical data, seed 5604 |
| [sensitivity.csv](results/sensitivity.csv) | Table 5, loss and axis mismatch |

For Table 4 obtain the two files listed in [raw.sha256](code/raw.sha256) from the raw_trace directory of [DTU Data v1, Brunel, Liu and Neergaard-Nielsen](https://doi.org/10.11583/DTU.29517107.v1). Keep the original filenames in one directory. No original HDF5 files are bundled.

~~~sh
python test.py --full --raw /path/to/raw_trace
~~~

The runner checks both hashes and file order, then compares all 16 rows. For m = 16 it drops four columns per 100-column group. The row bootstrap conditions on a fixed Gaussian training fit. Adjacent target columns exhibit variance reduction close to independent draws. This rejects that grouping as evidence of shared displacement. It says nothing about a separate experiment that can hold an unknown value fixed.

## Related work and contribution

The known-template likelihood follows [Baiju et al.](https://arxiv.org/abs/2609.30374). Repeated Gaussian access to latent draws also appears in [Wang et al.](https://arxiv.org/abs/2211.01743) for estimating distribution functionals. For a general discussion of simple binary testing and Hellinger distance see [Pensia, Jog and Loh](https://proceedings.mlr.press/v247/pensia24a.html). This note applies those ideas to a fixed binary decision, integer resource allocation and an audit of the assumed access model. It makes no priority claim.
