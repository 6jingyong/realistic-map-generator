# V0.23 气候、水文与游戏派生

## 地形是输入

沿用 V0.22 逐种子的双宽度地形守门。地形决定高程、地表和活动空间，植被及地貌可供环境和产出使用，气候场保持独立。游戏水道采用全球物理汇流的下游路径及河段数据。旧版源码、CLI 和浏览器入口仍可使用。派生前后的地形文件哈希与 `z`、`cont`、`plate` 数组指纹可用于验证。

## 阶段一 · 日照、风带与季节

以 23.44° 轴倾角和圆形轨道计算日均大气层顶辐照，分别对两个半年积分，输出 W/m²。温度以纬度基线、半年日照异常、近海热缓冲和每公里 6.1 °C 的高度递减近似。风场由信风、中纬西风和极地东风叠加，赤道辐合带随季节南北移动，固定风带系数代表这一版的参数选择。南北季节、赤道及高纬日照、零轴倾角对照和高度递减均通过独立合成测试。真实季风的海陆压差、自洽风向反转和天气事件在模型中无对应过程。 [NASA 地球能量与纬度](https://science.nasa.gov/earth/earth-observatory/climate-and-earths-energy-budget/)

## 阶段二 · 受岸线约束的海温与表层海流

最大相连海面为外海，海岸与极端纬线采用零法向通量。球面栅格上的流函数离散旋度生成海面流，利用洋盆东西向距离形成宽弱的东边界与窄强的西边界代理。方向随半球改变，赤道附近平滑过渡。海温由辐射背景、保守输运、松弛及沿岸 Ekman 离岸上升流的冷却代理组成。封闭的理想盆地验证了南北半球相反的副热带旋向、西侧加强和零越岸通量。底形沿用 V0.22，深层、潮汐、盐度、海冰动力与狭窄海峡流均超出此层。 [NOAA 表层与深层海流](https://oceanexplorer.noaa.gov/ocean-fact/currents/) · [NOAA 副热带环流及边界流](https://oceanservice.noaa.gov/education/tutorial_currents/04currents3.html)

阿塔卡马对照分成两次合成消融。固定山势，关闭冷却，与开启时相比，合成沿岸最高冷却点降低 7.48 °C，窗口陆地降水降低 2.96%。固定海温，仅关闭地形雨出项，迎风与背风窗口的降水比分别为开启/关闭的 3.56 与 0.12。海温和雨影均有独立信号，真实阿塔卡马还涉及副热带下沉、逆温和局地边界层。数值为合成模型响应，供机制检验。 [Pinto 等的阿塔卡马机制讨论](https://doi.org/10.1029/2023JD040462)

## 阶段三 · 水汽、产流与流域

水汽以海洋蒸发为源，按球面格面积在相邻格保守输运，固定物理距离并细分数值步，按辐合带、风暴带与迎风坡的雨出率沉降。预算记录海洋输入、降水和大气柱储量变化。地表每半年满足降水加融雪等于蒸散、径流与当期固态降水之和。液态降水受潜在蒸散限制，融雪从两个半年的固态降水中扣除，全年未融部分列作留存。气候各半年速率显示为年当量；取两者平均得到年率。陆地与湖面蒸散列为地表预算的出项，此版本的大气模块没有将其反馈为陆地水汽再循环。

汇流使用有方向的球面四邻接图，优先洪泛确定最低可达溢流面，同一溢流面连通洼地合并为一个湖，并选定溢流出口。湖泊用入流与附加蒸发需求确定平衡面积，水量足以越过溢流面时输出余量，终端湖保留内流。水深、湖位及多年地下水未校准。脉冲洪水、冰川流动和地下径流未展开。单盆金标在干时产生一个终端湖，湿时产生一个溢流湖。两条各 3,800 m³/s 的支流汇合后，河序为 2、河口为 7,600 m³/s。日期线金标验证了东西链接，干旱河段检查以本地径流和上游输入分别识别水源。 [USGS 大盆地终端湖](https://pubs.usgs.gov/publication/cir1516/full)

## 阶段四 · 河段、洪泛、潜在三角洲与水源

水道标记根据集水面积和年均流量，常流再要求两季低值达到阈值。通航候选要求较大集水和旱季流量、较低河段坡降，并且可以沿所有达标河段连续通到海。潜在洪泛带依据河道邻域和坡降、起伏。三角洲候选要求大流域常年供水、低坡低地、足够的输沙指数、较浅陆架和较低的海岸能量代理。河口测试接受低坡含沙供给充足的类型，拒绝高坡高能岸与贫沙河口。当前采样下输出潜势标记，尚未解析精细分汊、潮滩沉积和洪水频率。水源候选层按本格或邻接常流河道及溢流湖生成，终端湖水质未假定为淡水。浏览器主图筛掉部分短小物理河线，流域与完整下游索引仍可查询。 [恒河—布拉马普特拉—梅格纳三角洲沉积研究](https://www.sciencedirect.com/science/article/pii/S0272771421004972)

《文明 7》的公开开发说明提供了机制与可读性的方向。官方 1.3.1 更新说明明确提到纬度、降水、风向、雨影、河流水源对生物群系的作用；官方地球地图与更新说明把尼罗河、亚马逊等大河明确标为可航河段。官方支持说明也把近淡水、通航河段长度和资源关系作为玩法方面的取舍。这里借鉴的是公开的地形表达与策略层分工。河道判据、双季代理、汇流、潜在洪泛和河口皆为本项目自己的实现，独立存储用于之后平衡。起点、城市收益、船型吃水和整局平衡尚未验证。 [Firaxis 地图开发说明](https://civilization.2k.com/civ-vii/game-guide/gameplay/map-generation/) · [官方 1.3.1 更新](https://civilization.2k.com/civ-vii/game-update-notes/2025-dec-09-patch-1-3-1/) · [官方地球地图](https://civilization.2k.com/civ-vii/game-guide/gameplay/earth-map/) · [官方玩法更新说明](https://support.civilization.com/hc/en-us/articles/54088808418579-Civilization-VII-Patch-Notes-Apple-Arcade-August-26-2026)

## 探测结果与适用范围

6 个种子（其中 2 个留出）、每种两套分辨率全部通过冻结的全球均值门槛。跨宽度最大差值为陆地平均气温 0.17 °C、海温 0.061 °C、降水 5.50%、地表径流 18.43%。相对水量闭合误差最大约为大气 (7.7×10⁻¹⁶)、汇流 (1.3×10⁻¹⁵)。逐格检查了接收点邻接性、无环、流域出口身份和通航向下游连续性。12 张世界图的模拟分别记录了气候和洪泛/水系用时，512 宽度最慢约 6.3 秒与 0.5 秒，1024 宽度约 34.3 秒与 2.4 秒，来自同机并发实验。

1024 宽度的每张图有 488–1775 个常流水道采样格、9–47 个通航入海候选。河段数量和路径长度仍随采样而变，例如 42 的三角洲潜势由 512 的 24 处变为 1024 的 6 处；这些点供查阅，不能作逐河口稳定成果。原生 512 与 1024 使用不同的地形栅格，真正的流域拓扑可以变化。同一栅格由巨大裁成中型或大型时，汇流保持一致。原始 6 个程序世界的面积加权陆地降水约 151–300 mm/年，反映了本样本的陆海构型与湿源简化，模型尚未经真实气候资料校准，部分大内陆偏干。

## 复跑检查

旧地形阶段可按 STAGES.md 复跑。这里假设已有 V0.22 的地形矩阵目录 `terrain-matrix`。两个新的留出种子先按原发布 CLI 生成，随后同其他世界一起派生。

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python src/auto_world.py 3761887 --out held-out-terrain
python src/auto_world.py 7777771 --out held-out-terrain
sha256sum -c validation/results/v23/frozen.sha256
python validation/environment_goldens.py
python validation/environment_matrix.py terrain-matrix --out environment-output --pick development regression --jobs 4
python validation/environment_matrix.py held-out-terrain --out environment-output --pick held_out --jobs 4
python validation/environment_verify.py environment-output terrain-matrix held-out-terrain
python src/environment_export.py environment-output terrain-matrix held-out-terrain --seeds 42 314159 3761887 --dest my-map
python validation/environment_browser.py --viewer my-map --binary /path/to/chromium
```

最后一条需额外的 Playwright 与 Chromium。冻结数值模型的哈希与逐世界 JSON 位于 `validation/results/v23`。NPZ 中 `receiver` 是全球展平格索引，-1 表示无继续路径；`basin` 为全球出口格索引加 1，外海是 0。`channel` 位 1、2、4、8、16 分别是水道、通航候选、洪泛候选、三角洲潜势、常流水道。物理场的两季顺序为北半球暖半年、北半球冷半年。模型与浏览器无需在线数据。
