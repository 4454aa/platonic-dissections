# 第五份方向接近置换时，根标记不能混用两个坐标

假设四个母体顶点均来自原型 $Q$ 中的同一点 $A=e_0$。沿用[轨道与直径](movers.md)的记号，四个含顶点的位置为 $p_iQ$，$p_0=I$，$p_i(0)=i$。第五份为
$$
D=gQ,\qquad g(x)=B+R(x-A),\quad B=(b_0,b_1,b_2,b_3),\quad b_0\ge b_1\ge b_2\ge b_3 .
$$
由[半尺度排除](half.md)和[棱上排除](edge.md)，可设 $0<\delta=1-b_0<1/2$ 且 $s=b_2+b_3>0$。

在 $B$ 处取一个根标记，亦即
$$
I\in V,\qquad S_4=V\sqcup\bigsqcup_i p_i U,\qquad
hB\in Q\ (h\in U),\qquad hB\in D\ (h\in V).
$$
这样的标记可从趋于 $B$ 的一般 $D$ 内部点取极限得到。置换采用输入到输出的记号。令 $p$ 是任意固定 0 的置换。

**定理。** 若 $r=\|R-p\|_{\rm op}\le\delta/5$，则每个根标记中 $U$ 的元素都固定 0。因此 $p_i\in V$，从而四个 $p_iB$ 都在 $D$ 内。

在三维切向空间上，距离取 $|u|^2=u\cdot u/2$，算子范数不受此缩放影响。

## 一、峰值点

令 $e=1.225r\le0.245\delta$。置 $d_j=e_j-A$，$j=1,2,3$。则
$$
\|Rd_j-d_{p(j)}\|_\infty\le\sqrt{3/2}\,r\le e,
$$
因为坐标函数在坐标和为零的空间上通常欧氏范数为 $\sqrt3/2$。对任意 $x\in T$，上式对 $x-A$ 也适用。因此
$$
x\in Q\Rightarrow x_0\ge\delta-e,\qquad
y\in D\Rightarrow y_1\ge b_1-e .
$$
并且 $D$ 上第 0 坐标至多为 $b_0$，只在 $B$ 取到，因为每个 $(Rd_j)_0<0$。

反设某个 $h\in U$ 移动了 0，称这种标记为混合标记。[直径界](movers.md)要求 $(hB)_0=b_1>b_2$。特别地，$hB$ 在非零下标处有值 $b_0$。令
$$
m=\max\left(\max_{x\in Q,\,j\ne0}x_j,\ \max_{y\in D,\,j}y_j\right)\ge b_0 .
$$
一定能在某个 $x^*\in Q$ 的非零下标处取到 $m$。若不能，取一般 $D$ 内部点使一个坐标大于前一个最大值。在其置换轨道中，能进入 $Q$ 的点必须把这个坐标送到 0。因该轨道上 $Q$ 至多占五个位置，六个把该坐标送到 0 的置换中至少有一个给出 $D$ 的点。这违反 $D$ 上第 0 坐标的上界。

## 二、旋转误差的二次约束

以下同时考察 $x=x^*$ 及混合标记中的任意 $x=hB$，后者只取移动 0 的 $h$。写
$$
l=x_j\in\{m,b_0\},\quad j\ne0,\quad t=1-l-x_0,\quad k=p(j),\quad
u=Rd_j-d_k,\quad a=u_0,\quad \tau=|u|\le r.
$$
对 $hB$ 有 $t=s$。由 $|d_k+u|=|d_k|=1$ 得 $u_k=a-\tau^2$。令 $y=gx$，则
$$
y-B=l(d_k+u)+\sum_{i\notin\{0,j\}} x_i d_{p(i)}+w,\qquad \|w\|_\infty\le et.
$$
由 $y_0\ge0$ 及 $y_k\le m$ 得
$$
l-b_0+(1-e)t\le la\le l\tau^2+m-l-b_k+et .\tag{1}
$$
在 $x^*$ 处即有 $m-b_0\le mr^2$。再代入 $hB$ 的不等式，得
$$
m\le\frac{1-\delta}{1-r^2},\qquad
(1-2e)s\le 2mr^2,\qquad b_k\le 2mr^2 .
$$
因 $\delta(1-\delta)\le1/4$，有
$$
\frac{s}{\delta}\le\frac{2\delta(1-\delta)}{25(1-r^2)(1-2e)}
\le \frac{1}{50\cdot0.99\cdot0.755}<0.027 .
$$
于是 $b_1>0.973\delta$。另一方面 $2mr^2\le0.04\delta$，故 $k\ne1$。

若 $\delta\ge0.35$，令 $c=(1-\delta+s)/4$，
$$
X=c\mathbf1+\delta A-p^{-1}(b_2 e_2+b_3 e_3).
$$
这是母体内点，因为 $c>s$。由 $\|gX-pX-(B-A)\|_\infty\le e$ 知 $gX$ 与 $c\mathbf1+b_1e_1$ 的各项误差均至多 $e$。因此 $X'=p_1^{-1}gX$ 的三个非零下标坐标均在 $[c-e,c+e]$。下界为正，因为 $c-e\ge0.125-0.1225>0$。上界满足
$$
c+e\le 1/4+0.00175\delta<0.728\delta<b_1-e .
$$
最后一项亦小于 $\delta-e$。第 0 坐标为正，因为 $gX$ 的第 1 坐标至少为 $c+b_1-e>0$。故 $X,X'$ 及其小邻域都只能由 $Q$ 覆盖。但 $gX=p_1 X'$，迫使两份内部重叠。以下只需考虑 $\delta<0.35$。

## 三、朝向 1 号顶点的接触

对 $h\in V$，若 $h(0)=0$，则 $hB=B$。若 $h(0)\ne1$，由 $(hB)_1\ge b_1-e>b_2$ 得 $h(1)=1$。

[有限检查](mixed.cpp)给出以下三者至少一项成立。

1. $V$ 含 $(01)$ 或 $(01)(23)$。
2. $\{h(0):h\in U\}$ 包含 $1,2,3$。
3. $b_2=b_3$ 且 $\{h(0):h\in V\}$ 包含 $2,3$。

检查复用[半尺度检验](half.md)中生成根标记的部分，它只用置换打包、直径限制与顶锥夹角，生成标记不依赖 $b_0\le1/2$。因 $b_0>b_1>b_2$，只需考虑种类 3、7。按 $hB$ 相等合并时，第 0、1 号坐标的去向均不变，故上述性质可从合并结果读出。删除本节首段所排除的接触后，[记录](mixed.log)中两种情形分别留下 132、34 个标记。

第 2 项已被 $k=p(j)\ne1$ 排除。第 3 项下，$D$ 从 $B$ 起有两条方向为 $d_2,d_3$ 的射线接触，因为有关置换均固定 1，且 $b_2=b_3$。两方向夹角为 $60^\circ$，必是 $D$ 顶锥的两条极射线，见[角锥论证](corner.md)。所以 $Rp^{-1}$ 固定 $d_2,d_3$，这里用了 $r<0.07$，不同标准棱方向相距 1。该正交变换不可能是反射，因为反射与恒等相距 2，故 $R=p$，违反[方向障碍](README.md)。

因此第 1 项成立。令
$$
\beta=b_0-b_1,\quad z=\beta d_1+\gamma(e_3-e_2),\quad \gamma\in\{0,b_2-b_3\},
$$
选择使 $B+z\in D$ 的值。

## 四、用夹角封闭二次估计

固定一个混合的 $hB$，令 $J$ 为它与 $x^*$ 对应的两个 $\tau$ 的最大值，$H=mJ^2$。在 (1) 中把 $r$ 的上界收紧为 $J$ 得
$$
0\le m-b_0\le H,\qquad s,t\le\frac{2H}{1-2e}<2.42 H .
$$
因 $s>0$，有 $J>0$。这里 $e<0.086$。另有
$$
\frac{m+s}{\beta}\le
\frac{(1-\delta)/0.9951+0.027\delta}{1-2\delta}<2.22,
$$
右端用 $\delta\le0.35$ 核实。

$y-B$ 与 $z$ 的夹角至多 $60^\circ$，且 $|y-B|=|x-A|\ge l,\ |z|\ge\beta$。故
$$
\begin{aligned}
l\beta &\le z\cdot(y-B)\\
&\le \beta\bigl(l(1+u_1-a)+(2+2e)t\bigr)+s(m+s).
\end{aligned}
$$
最后一项来自 $|y_3-y_2-b_3+b_2|\le m+s$。用 (1) 的下界可得
$$
l u_1\ge-(1+3e)t-2.22s>-8.5H.
$$
设 $i$ 是 $2,3$ 中不等于 $k$ 的下标。由 $y_i\ge0$ 得 $l u_i\ge-s-(1+e)t>-5.1H$。又 $l(u_1+u_i)=l(\tau^2-2a)\le H$，所以这两项的绝对值都小于 $9.5H$。由 (1) 有 $0\le la\le2H+et$，再用 $u_k=a-\tau^2$ 得另两项也满足同一绝对值上界。

取 $\tau=J$ 的点。于是
$$
lJ<9.5\sqrt2\,mJ^2,\qquad
0.9951<\frac{l}{m}<9.5\sqrt2 J<9.5\sqrt2\cdot0.07<0.95,
$$
矛盾。最后，若所有 $h\in U$ 均固定 0，则 $p_i=p_jh$ 只可能有 $j=i, h=I$。因 $I\in V$，所以每个 $p_i$ 都在 $V$，定理得证。

## 核验

~~~sh
python3 -B verify.py --ubsan --only mixed
~~~

此项有限检查只核验第 3 节的三分法，其余部分是几何推导。
