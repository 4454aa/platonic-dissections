# 正十二面体 32 等分的局部证书

[主证明](../d32.md)说明格板、相位参数和局部拼接。[局部接线](../d32wire.md)与[内区接线](../d32flow.md)说明怎样把所有局部端口配对。群作用、奇偶群和标准格盒另见 [I32](../i32.md) 和[格板实铺](../route32.md)。

在研究包根目录执行下列命令即可核验有限部分，使用 Python 3.10 或更新版本的标准库。

~~~sh
python3 -B golden/verify.py
python3 -B golden/check_i32.py
python3 -B golden/d32/check.py
~~~

最后一条可以单独指定一个或多个名称，例为 `python3 -B golden/d32/check.py arms central`，两层中央模板都由 `central` 调用。

| 检查名 | 内容 | 生成图形的程序 |
|---|---|---|
| 每次必查 | 代数常数，带符号单步横移 | [check.py](check.py) |
| base | 五种上层条、十二种条带底层、两段中缝的上层掩码 | [face.py](face.py) |
| upper, lower, transition | 中缝上段、下段和交接区 | [face.py](face.py) |
| double6 | 双斜棱普通区 | [edge.py](edge.py) |
| tricore, triarm4 | 三重顶点与三臂 | [edge.py](edge.py) |
| minor, arms | 坐标棱、混合顶点两臂、向外传口的 8 层横移 | [edge.py](edge.py)、[vertex.py](vertex.py) |
| central | 混合顶点中央，包括向臂回收整星的情形 | [vertex.py](vertex.py) |
| gate, low, pure, end | 坐标顶尖两角及分层平移区域 | [apex.py](apex.py) |

[lib.py](lib.py) 给出 $\mathbb Q(\sqrt5)$ 算术、开区间切分和逐点核验器。扩展名为 `.z` 的文件均为 zlib 压缩的 JSON 字典。`masks.z` 是中缝上层要覆盖的点集，其适用范围和相邻条带条件由 base 检查。其余文件的值均为 `[附加参数, 中心字串]`。中心字串与目标点集按字典序一一对应。0 为非中心，1–8 减一后的三个低位分别指定中心向三个方向伸出的正负号。程序重建每一颗星，比较所需覆盖的点集，检查允许的接口和每个横截面的容量，最后确认每本证书用尽。无需信赖搜索程序。

另有 `python3 -B golden/d32/joins.py`，检查三组相位在顶尖、中缝交接、混合顶点和三重顶点的十二个局部窗口。该程序只是一项独立的有限抽查。它不作为所有相位和尺度拼接正确的证明。

## 可选搜索

从本目录的副本重新搜索时，另需 python-sat。程序在本目录写出断点文件 `.work`，完成后会写入对应的 `.z` 文件。保留 `masks.z`，可在干净的副本中按以下顺序运行。

~~~sh
python3 -B face.py base upper lower transition
python3 -B edge.py double6 tricore triarm4
python3 -B find_vertex.py minor arms
python3 -B find_elbow.py
python3 -B find_refit.py
python3 -B find_apex.py gate pure end low
python3 -B find_retry.py
python3 -B find_tail.py
python3 -B check.py
~~~

`find_elbow.py` 使用一个较小的中央模板，未能通过的项由 `find_refit.py` 取回两臂上的整星扩大重铺区域。`find_apex.py` 初扫时对低端指定了较短的冲突预算。第二遍可由 `find_retry.py` 继续，用邻近区间的既有证书给出初始猜测。必要时由 `find_tail.py` 对剩余的少数项提高预算，移动与普通条带的接缝。SAT 搜索受应用版本、起始解和预算影响，有限时间内不保证重建成功。核验随包所附证书不使用这些脚本。
