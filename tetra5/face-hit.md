# 三个与一个分配中，棱段与面心给出的直径下界

**定理。** 正四面体五等分中，三个母体顶点在原型上的原像为同一点，剩下一个顶点来自另一个点。假设两端顶角锥不对齐，则每份的直径严格大于母体棱长的 $2/3$。

允许反射和每份不连通。反设在棱长为 1 的母体中有这样的分割。母体各顶点由不同的一份独占，见[顶点独占](shared.md)。允许每份为有限多个闭三维多面体之并，内部两两不交。共同直径 $d\le2/3$。称母体顶点在各份中的原像所对应的两个点为尖端。由[双尖端界](../triple/bounds.md)，它们连成每份的唯一直径，两尖端的正四面体顶角锥都包含该份。二者连线在两锥中都不能沿棱，否则迫使对齐，见[过两端的支撑面](mirror-boundary.md)。四个占角位置分别独占一个母体顶点，第五份记为 $D$。

## 1. 为什么只须考察两个角锥

先处理三个同原像位置，再处理第四个占角位置。每次取其中一份，记其占据的顶点为 $P$，另一尖端为 $C$。为使 $|PC|=1$，临时以 $d$ 为长度单位，以 $P$ 为原点。在 $P$ 的角锥中，以三条单位棱 $u_1,u_2,u_3$ 为基。每两条不同的棱内积为 $1/2$，即系数向量的内积为
$$
      \langle x,y\rangle=\tfrac12\big((\sum x_i)(\sum y_i)+\sum x_i y_i\big).
 \tag{1}
$$
用 $c=(t_1,t_2,t_3)$ 表示 $C$，用 $W$ 将向量从上述基改写为 $C$ 处顶角锥的单位棱基下的系数。它保持 (1)。特别有
$$
               c\ge0,\qquad a=-W c\ge0,\qquad |c|=|a|=1 .
$$
考虑两种情况。

* 第一种，$P$ 的原像重复三次。这一份包含从 $P$ 的三条棱分别走 $\rho=1/2$ 的点，见[必含整段](triple-edge.md)，因为 $(1-d)/d\ge1/2$。
* 第二种，$P$ 是单独的母体顶点。此时 $C$ 重复，由同一条结论，这一份含从 $C$ 出发沿三条锥棱走 $1/2$ 的点。下面说明，先排除第一种占角份碰面心后，这一份还含从 $P$ 出发沿三棱各走
$$
                        \rho=1-1/\sqrt2
$$
的点。

在原来的长度单位下，第二种的 $P$ 对面面心 $J$ 到 $P$ 的距离为 $\sqrt{2/3}>d$。排除第一种占角份碰面心后，$J$ 只能在 $D$ 里。从 $P$ 出发沿任一棱走 $r$ 的点距 $J$ 的距离平方是 $r^2-4r/3+2/3$。当 $0\le r<\rho d\le(2-\sqrt2)/3$ 时，此值严格大于 $4/9$，所以该点不属于 $D$。它到三个其他顶点的距离均至少为 $1-r>d$，故只可能由 $P$ 处的一份覆盖。取闭包即得所需三个点。这个论证只用到了第一种的排除。

反设这一份含有某个面心。对面面心已被直径排除，故只须考虑经过 $P$ 的一个面，可取为由 $u_2,u_3$ 张成的面。因 $d\le2/3$，此面心在新单位下为 $(u_2+u_3)/(3d)$，故从 $P$ 到它的线段上的点
$$
 F=(u_2+u_3)/2
$$
必在两个角锥内。只是使用角锥的凸性，这里没有要求各份凸。写
$$
 b=W(F-c)\ge0,\qquad \alpha=\sum a_j,\qquad \beta=\sum b_j .
$$
下文为简洁起见将基向量和它的系数列用同一个符号表示。取 $t_2\ge t_3$，记
$$
\begin{aligned}
 p&=t_2+t_3,\quad h=t_2-t_3,\quad
 A=\sqrt{1-p^2/2-h^2/4},\\
 L&=A+p,\qquad
 v_j=\langle c,u_j\rangle .
\end{aligned}
$$
由 (1)
$$
\begin{aligned}
 &0\le h\le p,\qquad 3p^2+h^2\le4,\quad t_1=A-p/2,\\
 &(v_1,v_2,v_3)=(A,L/2+h/4,L/2-h/4),\\
 &L=2\langle c,F\rangle=t_1+3p/2,\quad
 r=|b|=\sqrt{7/4-L},\\
 &2-L=2\langle a,b\rangle=\alpha\beta+\sum_j a_j b_j .
\end{aligned}                                                     \tag{2}
$$
特别是 $\alpha\ge1,\ \beta\ge r$。

## 2. 求交体积与一条投影界

两顶角锥的交记为 $K$。按本篇的临时长度单位，以棱长 1 的正四面体的体积为 1。由于 $K$ 包含实际的一份，故
$$
                    |K|\ge 1/(5d^3)\ge27/40 .
 \tag{3}
$$
对非负单位向量 $t$ 写 $H(t)=\prod_j\langle t,u_j\rangle$，这里基用各自的三条锥棱。[顶角体积界](../triple/bounds.md)给出
$$
                 \big(\sqrt{H(c)}+\sqrt{H(a)}\big)^2\le 40/27 .
 \tag{4}
$$

**投影引理。** 假设某一端含有沿三条锥棱各走 $1/2$ 的点，将从该端指向对方的单位向量在该端的系数写作 $x$，对方朝这端的单位向量在另一基中的系数写作 $y$。令 $i,j$ 是两个不同下标，$x_i\ge x_j>0$，又任选对方一条单位锥棱 $u_m$，记
$$
   \xi=(x_i-x_j)/2,\qquad T=\frac{2\sum x_k-1}{x_j},\qquad
   \nu=\langle y,u_m\rangle.
$$
则
$$
        \nu\sqrt{1-\xi^2}\le (T+\xi)\sqrt{1-\nu^2}.                 \tag{5}
$$

为证，把从己方到对方的基变换记为 $R$，有 $Rx=-y$。系数列 $z_k=y+R u_k/2$ 非负，且 $\sum x_k z_k=(\sum x_k-1/2)y$。因此 $R(u_i-u_j)=2(z_i-z_j)$ 的各系数绝对值分别不大于 $T y_l$。三条锥棱投影到 $u_m^\perp$ 后两两内积非负，故这个单位向量在该平面中的投影长度至多 $T\sqrt{1-\nu^2}$。另一方面它与 $y$ 的内积绝对值为 $\xi$。将其沿 $y$ 和垂直于 $y$ 分解，在投影中前一项长度为 $\xi\sqrt{1-\nu^2}$，后一项长度至少为 $\nu\sqrt{1-\xi^2}$。这就证明 (5)。

## 3. 先分出靠近第 1 条棱及共面情形

在第二种情形，若 $L>3/2$，则 $t_1=0$。事实上由 (2) 有 $\beta<1/2$。从 $C$ 出发沿三条单位棱分别走 $1/2$ 的点都在 $P$ 处角锥内。$F$ 是这三点及 $C$ 的凸组合，$C$ 所占权重为 $1-2\beta>0$。因 $F$ 的第 1 坐标为零，$C$ 的第 1 坐标也只能为零。这个共面情形留到第 7 节。其余情形满足下列必要条件。
$$
 2-L+\rho(k_j-2v_j)\ \ge\
        r\sqrt{1+\rho^2-2\rho v_j},\qquad (k_1,k_2,k_3)=(1,3/2,3/2).
 \tag{6}
$$
这是从 $C$ 看 $F$ 和 $\rho u_j$ 的夹角至多为 $60^\circ$ 的直接表达式。

有限检验 tri 使用 (2)、(6)，在第二种仅考察 $L\le3/2$ 的情况下，得到以下三个范围之一，程序见第 8 节。

1. $p\le1/5$。
2. $t_1+t_3\le1/10$。
3. 仅在第一种，$t_3\ge0.36,\ h\le0.35,\ H(c)\ge0.4$。

第二个范围不能发生。记 $u=t_1+t_3>0$，若等于零则 $PC$ 沿棱。令 $D_2=1-v_2,\ \ell=L-3/2$。有
$$
 0\le D_2\le1-\sqrt{1-3u^2/4}\le0.4u^2,
 \qquad \ell=t_1/4+3t_3/4-3D_2/2,\qquad
 0.19u\le\ell\le0.75u .
$$
这已排除第二种。第一种中 (6) 的第 2 式平方，左减右正好为
$$
                  (1/4-\ell)(D_2-\ell)+D_2^2<0 ,
$$
也不可能。

第三个范围同样不能发生。用 (5) 取 $x=c,\ y=a,\ (i,j)=(2,3)$，取 $m$ 为 $a$ 的最大坐标下标。因 $\sum t_j\le\sqrt{3/2}$，有 $T<4.03,\ \xi\le0.175$，从而
$$
 s=\sqrt{1-\nu^2}\ \ge\
 \sqrt{\frac{1-\xi^2}{1+T^2+2T\xi}}>0.22 .
$$
同时 $\nu\ge1/\alpha\ge\sqrt{2/3}$，所以 $s\le1/\sqrt3$。若 $q=\alpha-a_m$，则 $s\le\sqrt3 q/2$。展开乘积得
$$
 H(a)=\frac{\nu}{4}\big(2\nu^2+2\nu q+3q^2/2-1\big)
     \ge\frac{\sqrt{1-s^2}}4+\frac{s(1-s^2)}{\sqrt3} >0.36 .
$$
最后可由凹性检查两端。这与 (4) 及 $H(c)\ge0.4$ 矛盾。

## 4. 靠近第 1 条棱时，把方向约束降到两个参数

现在 $p\le1/5$。记 $t=L-1,\ s=\alpha-1$。由 $L=A+p$ 得
$$
 0<t\le1/5,\qquad
 h\le p\le P=\frac{2(2L-\sqrt{7-3L^2})}{7}\le1.09t .
$$
这里的 $P$ 在第 4 至 6 节作为一个标量上界使用。$p=0$ 会使 $PC$ 沿棱，故已排除。中间的界由 $L\ge p+\sqrt{1-3p^2/4}$ 得到，最后一个可用 $P/t=2(L+1)/(2L+\sqrt{7-3L^2})$ 在 $1<L\le6/5$ 递增来检验。由 (2)
$$
 1\le\alpha\le\frac{2-L}{r}\le 2/\sqrt3,\qquad
 r\le\beta\le B=\frac{2-L}{\alpha}.
 \tag{7}
$$

对系数非负、长度为 $l$、系数和为 $S\le2l/\sqrt3$ 的向量，最大系数至少为
$$
                   (S+\sqrt{4l^2-3S^2})/2 .
$$
事实上最大系数 $z$ 至少为 $(2l^2-S^2)/S\ge S/2$，且 $z^2+(S-z)^2\ge2l^2-S^2$。上述下界在 $l\le S\le 2l/\sqrt3$ 上递减，而其余系数和的对应上界递增。

以下用 $i,l$ 表示 $a,b$ 各自的最大系数下标。它们必不同，否则 (2) 除以 $r$ 的右边至少为 $1+1/4$，但左边至多为 $2/\sqrt3$。用 $m$ 表示剩余下标。设
$$
\begin{aligned}
 q&=(\alpha-\sqrt{4-3\alpha^2})/2,\qquad b_*=(B-\sqrt{4r^2-3B^2})/2,\\
 a_0&=\alpha-q,\qquad b_0=B-b_*,\qquad C_0=2-L-\alpha r .
\end{aligned}
$$
这些带 0 的符号只表示界，角锥的三个棱下标为 $1,2,3$。上面的计算和 (2) 给出
$$
\begin{aligned}
 a_i&\ge a_0,\quad b_l\ge b_0,\quad a_m\le q,\quad b_m\le b_*,\\
 a_l&\le\min(q,C_0/b_0),\qquad b_i\le\min(b_*,C_0/a_0).
\end{aligned}                                                       \tag{8}
$$
在第二种情形，$a_m$ 还同时不超过下列两个量。
$$
 \frac{(2\alpha-1)P}{T-P/2},\qquad
 \max\left(\frac15,\frac{(2\alpha-1)U}
                    {T\sqrt{1-\xi_0^2}-\xi_0 U}\right),               \tag{9}
$$
其中 $U=\sqrt3 P/2,\ T=\sqrt{1-U^2},\ \xi_0=(\sqrt{0.97}-0.3)/2$。这是将 (5) 用于 $x=a,\ y=c$，选 $a_i,a_m$ 这两个系数，选对方的第 1 条棱，此时 $\nu=A\ge T$。若 $a_m=0$ 无须用 (5)，否则 $\xi=(a_i-a_m)/2\le1/2$ 先给第一式。当 $a_m\ge1/5$，由 $a_i^2+a_i a_m+a_m^2\le1$ 得 $\xi\le\xi_0$，给出第二式。

考虑单位向量 $v=W(u_2-u_3)$。从 $P$ 出发的两个必含点 $\rho u_2,\rho u_3$ 在 $C$ 处角锥内，其系数为
$$
         (1-\rho)a+\rho b\ \pm\ \rho v/2 .
$$
故 $|v_m|\le2(\lambda a_m+b_m)$，其中 $\lambda=1/\rho-1$，在第一、二种情形分别为 $1,\ 1+\sqrt2$。又
$$
 \langle v,a\rangle=\langle v,b\rangle=-h/2,\qquad
 \Delta=\sqrt{|a|^2|b|^2-\langle a,b\rangle^2}=\sqrt{3-L^2}/2 .
$$
由 $v\perp b-a$ 及 $|b-a|=\sqrt3/2$，$v$ 在 $a,b$ 平面内的投影长度为
$$
             \zeta=\frac{\sqrt3 h}{2\sqrt{3-L^2}}\le Z=\frac{\sqrt3 P}{2\sqrt{3-L^2}} .
$$
取该平面的单位法向量 $n$。若 $D_{jk}=a_j b_k-a_k b_j$，则适当选择法向正负后，
$$
               2\sqrt2\,\Delta n_m=3D_{il}+D_{im}-D_{lm}.             \tag{10}
$$
验算方法是先取 $n$ 与三条单位棱的内积，按 $i,l,m$ 排列为 $(D_{lm},-D_{im},D_{il})/(\sqrt2\Delta)$，因为三条单位棱的体积行列式绝对值为 $1/\sqrt2$。再用 (1) 的逆矩阵 $2I-\mathbf1\mathbf1^\top/2$ 求系数。每个系数泛函的范数恰为 $\sqrt{3/2}$，故
$$
 \sqrt{1-Z^2}|n_m|\le 2(\lambda a_m+b_m)+\sqrt{3/2}\,Z .
$$
令 $M=\sqrt{8(3-L^2)/(1-Z^2)}$，与 (10) 合并整理得
$$
 3a_i b_l\ \le\
 (M\lambda-b_l+b_i)a_m+(M-a_i+a_l)b_m
       +3a_l b_i+M\sqrt{3/8}\, Z .                                   \tag{11}
$$
这个不等式中 $a_i,b_l$ 可以换成下界，其他系数可以换成上界。右边含 $a_m,b_m$ 的两个系数均为正，因为 $M>3$，而非负系数都不大于其向量的长度。

对 (7) 至 (11) 作有限不等式检验 low，除了下面两小节处理的范围，均有矛盾。该检验只用 $t,s$ 两个参数。第 8 节列出复核方法。

## 5. 接近 $t=s=0$ 时的估计

设 $0<t+s=\epsilon\le1/1024$。此时
$$
\begin{aligned}
 q&\le3s,\quad a_i\ge1-2s,\quad
 1-\epsilon\le B\le1-0.99\epsilon,\\
 4r^2-3B^2&\ge3-4t-3(1-0.99\epsilon)^2\ge1.9\epsilon.
\end{aligned}
$$
第一式可由平方直接核对。故
$$
          b_l\ge1/2+0.6\sqrt\epsilon,\qquad
          b_m\le1/2-0.6\sqrt\epsilon .
$$
有 $Z\le0.76t$，所以 $M\le4$。将 $a_m,a_l\le3s,\ b_i\le1/2,\ \lambda\le2.415$ 代入 (11)，左边至少为 $1.5+1.8\sqrt\epsilon-4\epsilon$，右边至多为
$$
          (4\cdot2.415+0.5)3s+(3+5s)(0.5-0.6\sqrt\epsilon)+4.5s+4t
          \le1.5-1.8\sqrt\epsilon+38\epsilon .
$$
这与 $3.6\sqrt\epsilon>42\epsilon$ 矛盾。

## 6. 第一种情形的 $\alpha\ge1.15$ 范围

此时由 (7) 及 $(1-t)/\sqrt{0.75-t}$ 递减得 $t<0.013$，所以 $p<0.015$。并有
$$
\begin{aligned}
 r&>0.858,\quad B\le1/1.15,\quad
 4r^2-3B^2\ge3-4t-3(1-t)^2/1.15^2>0.855^2,\\
 b_l&>0.85,\quad b_i+b_m<0.008,\qquad
 C_0\le1-t-1.15\sqrt{0.75-t}<0.0041,\qquad a_l<0.005 .
\end{aligned}
$$
在第一行中，下界关于 $t$ 递增。由
$$
 (a_i-a_m)^2=4-3\alpha^2+2\alpha a_l-3a_l^2<0.21^2
$$
得 $0.46<a_m\le a_i<0.69$。由 (10) 及相应的第 $i$ 系数的式子，$n_i,n_m$ 异号，绝对值均大于 $0.87$。事实上两式在分子中含 $b_l$ 的部分分别为 $-(3a_m+a_i)b_l$ 和 $(3a_i+a_m)b_l$，其绝对值至少是 $(2\cdot0.46+1.145)0.85$，其余项绝对值总和各小于 $0.006$，分母至多为 2。因 $\zeta<0.01$，所以 $v_i,v_m$ 异号，绝对值均大于 $0.84$。

现在把 $K$ 按 $P$ 处系数 $z_1,z_2,z_3$ 分成 $z_2\ge z_3$ 与 $z_3\ge z_2$ 两部分。记 $\gamma=-W$，从 (2) 及 $W F=b-a,\ Wc=-a$ 得
$$
 \gamma_{j1}=\frac{(1-p)a_j+p b_j+h v_j/2}{t_1},
 \quad \gamma_{j2}=a_j-b_j-v_j/2,\quad
 \gamma_{j3}=a_j-b_j+v_j/2 .
$$
对第一部分选 $j\in\{i,m\}$ 使 $v_j<0$。由 $|v_j|\le\sqrt{3/2}<1.23$，
$$
 \gamma_{j1}\ge0.96a_j,\quad
 \gamma_{j2}\ge a_j+0.412,\quad
 \gamma_{j2}+\gamma_{j3}\ge2(a_j-0.008).
$$
由于 $\gamma z\le a$，改用非负系数 $z_1,z_2-z_3,z_3$，这部分的体积最多为
$$
 \frac{a_j^3}{\gamma_{j1}\gamma_{j2}(\gamma_{j2}+\gamma_{j3})}
 \ \le\ \frac{1}{1.92}\,\frac{0.46}{0.46-0.008}\,\frac{0.69}{0.69+0.412}
 <1/3 .
$$
另一部分选 $v_j>0$，体积同样小于 $1/3$，与 (3) 矛盾。

## 7. 第二种情形中的共面情况

现在 $t_1=0$。两尖端沿一张公共支撑面连接。的确，过 $PC$ 并包含一个锥的支撑半空间也包含另一锥，因为另一尖端处有完整角邻域。两锥在此平面中各有夹角为 $60^\circ$ 的两条棱，第三条棱指向同侧。取平面内从 $P$ 出发的两条单位棱为 $u,v$，角度依次为 $0^\circ,60^\circ$。设 $PC$ 的方向角为 $\phi$。将 $C$ 处同平面的两条单位棱写成 $w,z$，其方向角依次为 $180^\circ+\phi+\theta,120^\circ+\phi+\theta$。因 $PC$ 在两锥中都不沿棱，$\phi,\theta$ 都严格在 $0^\circ$ 至 $60^\circ$ 之间。同时交换两端的棱并反转平面定向，可使 $\phi+\theta\le60^\circ$。

本节另用 $U,t,a,b$ 表示平面上的四个系数，
$$
 \overrightarrow{PC}=Uu+t v,\quad \overrightarrow{CP}=a w+b z,
 \quad U=\sqrt{1-3t^2/4}-t/2,\quad a=\sqrt{1-3b^2/4}-b/2.
$$
它们均严格在 0 与 1 之间。写
$$
 \mu=Ua-t b,\qquad \nu=Ua+Ub+t a,\qquad
 \kappa=\nu-\mu,\quad f=(1+\mu+\nu)/3,\quad g=(1+\kappa-\mu)/3 .
$$
则 $u=-\mu w-\kappa z,\ v=-\nu w+\mu z$。例如 $\mu=\sin(60^\circ-\phi-\theta)/\sin60^\circ\ge0$，$\nu=\sin(60^\circ+\phi+\theta)/\sin60^\circ$，$\kappa=\sin(\phi+\theta)/\sin60^\circ$。将第三条单位棱也补上，它沿该面法向的分量为 $\sqrt{2/3}$，切向分量为另两棱之和的 $1/3$。因此用 $P$ 处的三棱作基，$K$ 的精确条件为
$$
 x,y,z_0\ge0,\quad
 \mu x+\nu y+f z_0\le a,\qquad
 \kappa x-\mu y+g z_0\le b .                                         \tag{12}
$$

因为 $F=(u+v)/2,\ \rho u,\ \rho v$ 属于 $K$，
$$
      2a\ge\mu+\nu,\qquad 2b\ge\nu-2\mu,\qquad
      a\ge\rho\nu,\qquad b\ge\rho\kappa .                              \tag{13}
$$
其中 $\rho=1-1/\sqrt2$。再由第一、四式，消去 $b$ 得
$$
  2(1-\rho(U+t))t\ \ge\ \tfrac43\rho(U-t)(1+U+t/2).                     \tag{14}
$$
具体地，若 $U\le t$，式子自动成立。否则用 $(2-2U-t)a\ge(U-t)b$，$b(1-\rho(U+t))\ge\rho t a$ 及 $2-2U-t=3t^2/(2(1+U+t/2))$ 即得。这里 $t>0$，因此消去了一个 $t$。

若 $\mu>0$，可进一步限体积。暂去掉 (12) 中的 $y\ge0$，以 $y'=y+(b-\kappa x-g z_0)/\mu$ 代替 $y$。其余约束化成
$$
               x,y',z_0\ge0,\qquad x+\mu\nu y'+f z_0\le U.
$$
这个变换行列式为 1，用到了 $\mu^2+\nu\kappa=1,\ \mu f+\nu g=f,\ \mu a+\nu b=U$。令
$$
                 \omega=\min(b,\kappa a/\mu,g a/f).
$$
非负坐标下 $\kappa x+\mu y'+g z_0<\omega$ 的小四面体完全处于刚才扩大后的区域内且 $y<0$。因为这时 $\mu x+f z_0\le a$，第一条含 $y$ 的不等式自动成立。由 (3) 得
$$
           \frac{27}{40}\le\frac{U^3}{\mu\nu f}
                                   -\frac{\omega^3}{\mu\kappa g}.      \tag{15}
$$
最后 (4) 中两个乘积分别是 $(U+t)(2U+t)(U+2t)/8$ 和 $(a+b)(2a+b)(a+2b)/8$。有限检验 common 表明，$\mu\ge0$ 与 (4)、(13)、(14) 及 $\mu>0$ 时的 (15) 不可能同时成立。这排除了共面情形。

## 8. 两个实参数上的有限检验

程序使用整数表示闭区间，公共分母为 $2^{36}$。乘法取四个端点乘积的范围，两端分别向下、向上舍入。除法只用严格正分母，开方用整数平方根，根号内若包含负数，则对其与零的较大者开方。没有使用浮点运算。每个未完成的正方形参数盒分别在两方向对半分割。计数超过规定值，或不能继续细分，都不算完成。

* tri 从 $[0,2]^2$ 上的 $(p,h)$ 起步。用 (2) 的可行性、第二种时的 $L\le3/2$ 和 (6) 剔除，再核对第 3 节的三个范围。程序只在整个盒子落入某范围时，才交给该范围的后续证明。
* low 从 $[0,1]^2$ 上的 $(t,s)$ 起步。先用 $t\le1/5,\ s\le0.155$ 和 (7)，以及第 5、6 节完整覆盖的范围。其余用 (8)、第二种的 (9) 确定各界，若 (11) 左侧的下界仍严格超过右侧上界，就排除整个盒子。
* common 从 $[0,1]^2$ 上的 $(t,b)$ 起步。用第 7 节的条件检验。只有 $\mu$ 等所有分母的区间下端均严格为正时，才会使用 (15)。

由此，四个占角位置都碰不到任何面心。由于它们闭，$D$ 在四个面心处都覆盖母体的相对邻域。这与[四面心限制](inversion.md)矛盾。

[程序](face-hit.py)和[记录](face-hit.log)对应本篇的五个二维检验，依次检查 3321、641、273、805、1233 个闭盒，合计 6273 个。可从本目录运行

~~~sh
python3 -B verify.py --only inversion face-hit
~~~

另外，[顶点独占](shared.md)、[两个尖端](../triple/bounds.md)、[必含棱段](triple-edge.md)和[四个面心](inversion.md)给出上文用到的几何归约。此结论没有排除直径更大的三个与一个分配，也未把下界 $2/3$ 推广到两个与两个的分配。
