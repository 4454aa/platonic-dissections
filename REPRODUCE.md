# 如何复核这些等分

[研究目录](README.md) · [41 种完整实例](CATALOG.md) · [在先工作](PRIOR-ART.md) · [判定问题](decidability/README.md)

本版汇编多次 Codex 研究的成果，选材截止 2026 年 12 月 27 日 14:12（UTC+8）。保留证明、构造数据、所引用的核验程序、部分搜索程序及核对用输出。发布时另编总览、索引、在先工作对照、逆向核验和查询页。这里的时间是选材截止时间，不能用来确定某项结果的首次发现时间。

复核前请先分清三个问题。

1. **表中每个位置是否恰好被覆盖一次？** 对有限实例，可以直接重放，重点看放置、重数、邻接和体积。
2. **这些离散区域能否给出所声称的三维原型？** 需要核查切面、共享边界与连通性的证明。只看种子上某一位的连通分量数，有时会得出错误的结论。
3. **构造能否推广到无穷多份数，或排除一整类放置？** 还要审读一般性、归约完备性和精确算术范围。一个受限搜索返回零个解，只能用在其前提内。

## 先做两次小实验

从仓库根目录运行。Python 3.10 以上版本即可，无需安装外部包。保留断言，勿用 `-O` 或设置 `PYTHONOPTIMIZE`。

```sh
python3 -B five/check.py
python3 -B tetra7/check.py --original
python3 -B tetra7/backward.py
```

### 正八面体五等分

[整数检查器](five/check.py)读取 [8,981 字节的种子](five/seed5.z)。每份 19,176 个秩区域的五个像覆盖 95,880 个目标区域。细分后对应每份 102,336 个旗四面体。六套原型的支撑并集包含 8,649 个沿面连通的完整胞体。由[几何论证](five/README.md)和[分带引理](connected/lemma.md)得到内部路径连通性。演示中每份 3,196 个完整胞体的模型是[另一个构造](octa5/正八面体五等分.md)。

### 正四面体七等分

[正向检查](tetra7/check.py)由 [2,213 字节的表](tetra7/t7.hex)生成三套解，每套应显示 `4728 x 7 = 33096 chambers`。[逆向检查](tetra7/backward.py)不导入前一程序。它从几何顶点、棱和面枚举目标旗，再应用七个逆变换来查表。两种程序共享原始数据及[构造定义](tetra7/README.md)，计算覆盖的方向不同。

预期逆向输出为

```text
PASS 132048 target flag/band pairs, 18864 prototype bands, one cross-edge component
```

这里的 132,048 计入了细分后的旗和三条带。不能把它与单张表的 33,096 个室直接比较。沿边连通仍允许路径经过边，不能据此推出内部路径连通。

## 分组重放

[入口脚本](reproduce.py)只运行指定组，使用临时目录编译。先运行前三行就能核对索引及主要实例中的有限数据。第四行还会执行受限模型的排除程序。

```sh
python3 -B catalog.py --check
python3 -B reproduce.py examples families
python3 -B connected/recheck.py positive
python3 -B reproduce.py connected logic five angles groups seven grid
```

下表记录发布整理时实际重放的范围。[分组输出](audit/replay.txt)汇集各次计算结果，已略去含本机路径的命令行和行末空格。各行的“通过”只指所列程序在本次数据上成功结束且核对结果符合预期。各组可用 `python3 -B reproduce.py 组名` 单独重跑。

| 组名 | 核对内容 | 本次记录 |
|---|---|---|
| `examples` | 基础证书、正八面体奇数份及 22 份、两个重点构造 | 通过。27 张基础表共 368,208 个像。按相应规则分带后 27 个支撑沿顶点连通，其中 20 个沿边连通 |
| `connected` | [保向构造](connected/README.md)、三维导出、翻倍、候选表与同目录的受限排除 | 通过。19 套保向内部连通构造，另验 22 张表共 407,760 个像 |
| `families` | [格杆](unbounded/README.md)、[黄金比例坐标](golden/README.md)及其拼接样本、[六等分族](smallgold/D6.md)、18 份模板与 [45 份](fortyfive/README.md) | 通过。尺度 27 的三张板共 3,285 根实际三连杆，13,140 个原型原子各作用 18 次。黄金坐标目录的 12 个检查脚本均通过 |
| `logic` | 旗量、归约局部构件和交换关系 | 通过。交换检查共 5,040 个匹配，连接 180 个放置 |
| `five` | [正四面体五份](tetra5/INDEX.md)及[双原像](pairs/README.md) | 通过。前者 17 项，后者 4 项。启用未定义行为检测 |
| `angles` | [角度区间](arcs/README.md)与两个 45 度边界表 | 五个区间与两个边界表通过，启用未定义行为检测 |
| `groups` | 有限群、倾斜方向的分类与局部排除 | 通过。适用范围见 [finite](finite/) 与 [tilted](tilted/) |
| `seven` | 七等分的取向、角部和放置限制 | 通过。另对 `icosa_one`、`twist_one` 和 `twist_pair` 开启未定义行为检测，输出与仓库记录相符 |
| `grid` | 七等分的两级网格限制 | 两项枚举通过 |
| `smt` | 仅对一份且最多一个四面体的实例试运行 | 正四面体为 `sat`，正二十面体为 `unsat`。这是[编码器](decidability/bounded.py)的简单自检 |
| `counts` | [顶点偏移](unbounded/vertices.md)、[奇数份上限](unbounded/vertex_large.md)及 [21 份角部](unbounded/t21.md) | 通过。枚举 11、13 份的顶点偏移等情形，重建的 180 个角部候选与原表一致 |
| `sat` | [正八面体特定模型](octa5/README.md)与正四面体的限定放置 | 通过。指定的 25、27、29、31、33 份顶点模型测试未留候选。21 份剩下的 180 个模式在半径 7 和 9 分别排除 176 和 4 个 |

### 两组耗时较长的受限模型检查

```sh
python3 -B reproduce.py counts
python3 -B reproduce.py sat
```

`counts` 重放顶点平移等受限模型和 21 份角部候选表。`sat` 检验正八面体指定模型、未知放置的顶点条件和 21 份残余情形。两组检验有特定的放置假设，无法排除对应份数的一般解。它们不参与上述 41 种肯定实例的验证。需要从头运行全部 12 组时可用 `python3 -B reproduce.py all`。大规模枚举可能比检查肯定证书慢很多。

### 环境

- `examples`、`families`、`logic` 和 `connected/recheck.py positive` 只用 Python 标准库。整理时分别使用过 Python 3.14.7 和 3.12.16。
- 涉及 C++ 的组需支持 C++17 和 128 位整数扩展的编译器。核验使用 Apple Clang，保留断言。`five`、`angles` 需支持 UBSan。`angles` 另需 GMP 及其 C++ 接口，必要时将 `GMP_PREFIX` 指向含 `include` 和 `lib` 的安装前缀。
- `sat` 另需 `python-sat`（含 CaDiCaL 1.9.5），`smt` 需 `z3-solver`。对应测试环境为 Python 3.12，包版本为 `1.9.dev27` 与 `5.5.0.0`。搜索程序不属于上述默认的肯定实例检查，重新搜索时可能得到不同的有效原型。

## 查询与三维演示

本地打开 [docs/index.html](docs/index.html)，或单独保存 [docs/octahedron.html](docs/octahedron.html) 后打开。查询匹配和三维演示可以离线运行，查询结果中的论文链接指向 GitHub。分带演示和完整胞体演示都提供数据下载。

使用 Node.js 24 和 Python 重新生成演示、核验几何数据，无需安装前端依赖。

```sh
node demo/sync-seed.cjs
node demo/tests/verify.cjs
node demo/tests/verify-bands.cjs
node demo/build.cjs
```

本次核验涵盖 15,980 个完整胞体、575,280 个分带归属、8,649 个胞体的实际三角形邻接、79 个剖切高度和 2,800 条视线。另在未登录的桌面和手机宽度浏览器中测试[线上查询页](https://platonic-dissections.zhangyingqi-150.chatgpt.site/)，并核对全部 41 个索引键。三维渲染使用浮点数，精确覆盖以数学定义与整数验证器为准。

索引由 [catalog.py](catalog.py) 生成。修改数据后直接运行 `python3 -B catalog.py` 会重写 [CATALOG.md](CATALOG.md) 和 [docs/examples.js](docs/examples.js)。同一份数可以有多张表，不能将各组核验的数量相加当成新的份数总数。

[在先工作与文字、代码抽查](PRIOR-ART.md)单独列出外部材料及版本。这里所有复核都属于研究稿的内部检查，未经同行评议或证明助理验证。
