# Realistic Map Generator

球面地图生成器，用于研究大陆构造、气候与水系。仓库包含两套离线查看器、合成世界样例和可复跑的验证脚本。

克隆本仓库或下载 GitHub ZIP 后，打开 **environment-viewer/index.html**。随包样例 42、314159 和 3761887 各有两套采样。可切换年均及北半球暖、冷两个半年，查看太阳入射、气温、风带、海温、洋流、降水、融雪相关量、潜在植被、径流、流域以及游戏候选层。点击主图检查河段和流域，点击全球概览切换取景；选中陆地点后可以定位流域出口。中型、大型和巨大全球共享全球数据和流域索引。

旧地形查看器仍可独立打开 **viewer/index.html**。本阶段只读取通过 V0.22 选择的地形，回退种子在 V0.17 地形上添加同一套派生层。

## 生成并打开自己的世界

需要 Python 3.12 及 requirements.txt 中的依赖。示例中的种子、宽度和输出目录可以修改。

```sh
python -m pip install -r requirements.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python src/auto_world.py 314159 --out terrain-output
python src/environment_cli.py terrain-output 314159 --width 512 --out environment-output
python src/environment_cli.py terrain-output 314159 --width 1024 --out environment-output
python src/environment_export.py environment-output terrain-output --seeds 314159 --dest my-map
```

最后打开 **my-map/index.html**。也可以直接使用已有地形目录，派生命令自动读取该目录的 V0.22 守门文件。目录缺少判定文件时选用 `old`，可以用 `--mode` 显式指定研究分支。地形 NPZ 和环境 NPZ 独立，导出环节检查其哈希是否配对。区域视图仅裁剪，河段和水量属性仍取自完整流域。

## 证据文件

- [ENVIRONMENT.md](ENVIRONMENT.md) 说明每阶段机制、真实案例、游戏设计取舍及复跑命令。
- **validation/protocol-v23.json** 记录冻结的 6 个种子、两种分辨率和判定口径。
- **validation/results/v23/** 保存合成金标、逐世界预算和候选、性能实测、浏览器检查及原地形哈希。
- **samples/v23/** 是 Chromium 实际从离线入口渲染的地图。
