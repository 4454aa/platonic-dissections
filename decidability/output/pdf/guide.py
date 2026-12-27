"""Build the four-page Chinese research guide on macOS with ReportLab."""
from pathlib import Path
from reportlab.pdfgen import canvas
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfbase import pdfmetrics
from reportlab.lib.pagesizes import A4
from reportlab.lib.colors import HexColor

out=Path(__file__).with_name("正多面体全等等分判定性导读.pdf")
for name,path,idx in (("body","Supplemental/Songti",6),("title","STHeiti Medium",1),("small","STHeiti Light",1)):
    pdfmetrics.registerFont(TTFont(name,"/System/Library/Fonts/"+path+".ttc",subfontIndex=idx))
W,H=A4
c=canvas.Canvas(str(out),pagesize=A4,pageCompression=1,invariant=1)
c.setTitle("正多面体全等等分的判定性 | 研究导读")
c.setAuthor("正多面体全等等分研究")
L=46; R=W-L; width=R-L
ink="#142E42"; muted="#415F70"; teal="#006B65"; gold="#985121"; faint="#EAF4F2"; sand="#FBF2E8"; line="#C7DBDF"
def rect(x,t,w,h,color):
    c.setFillColor(HexColor(color)); c.rect(x,H-t-h,w,h,fill=1,stroke=0)
def rule(t,x=L,x2=R,color=line,weight=.65):
    c.setLineWidth(weight);c.setStrokeColor(HexColor(color));c.line(x,H-t,x2,H-t)
def write(x,t,s,size=12,font="body",color=ink,align=0,maxw=None):
    if font in ("title","body","small"):
        missing=set(a for a in s if ord(a) not in pdfmetrics.getFont(font).face.charWidths)
        assert not missing,(s,missing)
    dx=pdfmetrics.stringWidth(s,font,size)
    if maxw is not None: assert dx<=maxw+0.2,(s,dx,maxw)
    x-=dx*align
    assert x>=L-.1 and x+dx<=R+.2,(x,t,dx,s)
    c.setFont(font,size); c.setFillColor(HexColor(color)); c.drawString(x,H-t,s)
def para(t,s,x=L,w=width,sz=12,lead=20,font="body",color=ink,limit=None):
    lines=[]; a=""
    for ch in s:
        if ch=="\n":
            lines.append(a);a="";continue
        if pdfmetrics.stringWidth(a+ch,font,sz)>w:
            left=a[-1:] if ch in "，。！？、）】」”" or a[-1:] in "“（「" else ""
            lines.append(a[:-1] if left else a);a=left
        a+=ch
    if a:lines.append(a)
    for j,b in enumerate(lines):
        write(x,t+j*lead,b,sz,font,color,maxw=w)
    end=t+(len(lines)-1)*lead
    if limit: assert end<=limit,(s,end,limit)
    return end
def page(n,label,title,subtitle):
    c.bookmarkPage(str(n));c.addOutlineEntry(title,str(n))
    rect(L,33,19,4,teal)
    write(L+27,38,"离散几何  /  可计算性",9.6,"title",teal)
    write(R,38,f"研究导读     {n:02}   /   04",9.6,"small",muted,1)
    rule(51);write(L,81,label,11,"title",teal)
    write(L,118,title,25,"title")
    write(L,146,subtitle,11.2,"small",muted)
    rule(783)
    write(L,805,"正多面体全等等分判定性研究     /     2026.12.27",9,"small",muted)
    write(R,805,"研究手稿，未经同行评议或完整形式化验证",9,"small",muted,1)
def head(t,txt):
    write(L,t,txt,15,"title",teal)
def ref(t,s):
    write(L,t,s,9.6,"small",muted)
def panel(t,h,heading,txt,warning=False):
    color=gold if warning else teal
    rect(L,t,width,h,sand if warning else faint);rect(L,t,3,h,color)
    write(L+15,t+23,heading,13.5,"title",color)
    para(t+45,txt,L+15,width-29,11.8,18,limit=t+h-10)
def table(t,cols,rows,rh=33,sz=11.3):
    assert sum(cols)<=width+.2
    for j,row in enumerate(rows):
        y=t+j*rh
        if j==0 or j%2==0: rect(L,y,width,rh,ink if j==0 else "#F1F6F7")
        x=L
        for cell,w in zip(row,cols):
            write(x+9,y+rh*.5+4,cell,sz,"small" if j else "title",ink if j else "#FFFFFF",maxw=w-13)
            x+=w
    rule(t+len(rows)*rh)
def circle(x,t,r,color):
    c.setFillColor(HexColor(color));c.circle(x,H-t,r,fill=1,stroke=0)

page(1,"01    主问题","正多面体全等等分能否判定？","输入只有一种实心正多面体 P 和正整数 k。能否有一个算法对所有输入都停机？")
panel(168,99,"一般情形可半判定，统一判定仍未解决","有解时，逐步增加原型的四面体片数上限，最终一定能找到解。无解时，这项搜索可能一直继续。本研究没有得到总停机算法，也没有证明它不存在。")
head(302,"怎样才算一份")
para(328,"取一个原型 Q，它由有限个满维闭凸多面体组成，可以不连通。每一份都用一个刚体运动整体搬动 Q，允许镜像。各份内部两两不交，并集恰好是 P。选其中一份作为 Q，就可令第一个运动为恒等。",limit=382)
head(414,"固定每份至多 t 个四面体，如何判断")
for j,(lab,s) in enumerate([
    ("包含","用正交矩阵和平移描述每个运动，要求像四面体的所有顶点都在母体内。"),
    ("无重叠","任意两个不同的像四面体之间都能放置一张弱分离平面，允许边界接触。"),
    ("无缺口","各四面体体积之和乘以 k 等于母体体积。有限闭并若漏点，必漏正体积。")]):
    y=447+j*34
    write(L,y,lab,11.6,"title",teal)
    write(L+55,y,s,11.6,"body",maxw=width-55)
para(554,"这些条件只含有限个实多项式等式与不等式。实闭域判定保证每轮停机。有解时还可选实代数数坐标。任意有限多面体并都可剖成四面体，所以搜索能覆盖全部肯定输入。",limit=606)
panel(624,111,"还差的恰是一个可计算上界","若能计算 B(P, k)，保证每个有解输入至少有一个原型只需这么多片，就能在该界内判定。反过来，有了总判定器，可先判断有无解，有解再搜索最小片数，无解时把界定为 1。",True)
ref(761,"证明和程序     bounded.md  ·  bounded.py  ·  check_bounded.py")
c.showPage()

page(2,"02    适用范围","哪些限制已给出完整判据？","本页允许镜像，放置可以自由选择。表中每个数字代表它的所有正约数，同行取并集。")
table(172,[133,108,132,width-373],[
 ("实心母体","共同不动点","保持同一直线","保持同一平面"),
 ("正四面体 T","24","6，8","6，8"),
 ("正方体 C","48","任意正整数","任意正整数"),
 ("正八面体 O","48","12，16","16，24"),
 ("正十二面体 D","120","8，12，20","8，12，20"),
 ("正二十面体 I","120","8，12，20","8，12，20")],rh=31)
para(385,"各列分别要求所有相对运动固定同一点，或将同一条空间直线、同一张空间平面映回自身。直线、平面可任选。例如正八面体保持平面时能有 24 份，保持直线时却不能。仅要求所有朝向保持一个无向方向，条件更弱。",limit=434)
head(470,"为什么不能拿一套放置的片数作统一上界")
write(L,497,"单位正方体二等分，下面只画沿平移方向的一条一般截线。",11.8)
for j,(n,label) in enumerate([(2,"位移 1/2"),(8,"位移 1/8")]):
    top=516+40*j;start=L+91; span=width-91
    write(L,top+17,label,11.3,"small")
    for m in range(n):
        rect(start+m*span/n,top,span/n-.7,24,teal if m%2==0 else "#DAE6EA")
        write(start+(m+.5)*span/n,top+16,"原型" if m%2==0 else "平移像",9.3,"title","#FFFFFF" if m%2==0 else muted,.5)
para(610,"位移固定为 1/(2m) 时，从最左端起只能交替取舍，原型必须占据 m 个分离区间。一个凸片在截线上至多给出一个区间，故至少要 m 片。若放置可自选，同一问题用一块长方体就够了。",limit=654)
panel(675,67,"另一项可判定的限制","给出每份的凸片数上限也足够。用与其他份各凸片的分离面，就能给每片的面数设界。")
ref(761,"对应手稿     common-point.md  ·  invariant-line.md  ·  invariant-plane.md  ·  bounded.md")
c.showPage()

page(3,"03    一般解的必要条件","放置必须生成一个实际对称","本页只讨论正四、八、十二、二十面体，且 k 大于 1。正方体的纯平移分层是例外。")
panel(168,102,"定理 AR   ·   允许无限运动群","对任何一套等分，把各相对运动及其逆有限次复合，可得到一个非恒等的母体对称。即使最初列出的运动不含该对称，生成的群也必须包含它。这里连对称中心的位置都要正确。")
head(304,"证明的核心")
para(333,"以母体中心为原点，记相对运动生成的群为 Γ，母体对称群为 F。把各放置相加得到左卷积算子 M，在 Γ 上用计数测度研究平方可和函数。手稿分别证明两件事。",limit=379)
for j,(num,txt) in enumerate([
    ("1","M 的伴随有非零核，所以 M 的像不稠密。"),
    ("2","交群 Γ ∩ F 的指示函数却属于 M 的像的闭包。")]):
    y=395+j*27;circle(L+9,y-4,8,teal);write(L+9,y-1,num,9.4,"title","#FFFFFF",.5)
    write(L+27,y,txt,12.1)
para(455,"若交群只含恒等元，那么单位点质量在闭包内。像对右平移不变，所有点质量也都在闭包内，产生矛盾。手稿通过面、棱、端点上的逐次跳跃建立上述两点。四面体还需要对反射树上的路径取平均。",limit=500)
head(534,"定理 AS   ·   奇数份的模二检验")
para(561,"若每个相对朝向都是同一正交坐标系下的有理矩阵，则分母可取奇数，模二后都是置换矩阵。奇数份时，把这些矩阵模二相加，所得矩阵必须奇异，等价于至少一行和至少一列全为 1。",limit=606)
for j,(vals,lab,col) in enumerate([(["100","010","001"],"排除这套朝向",gold),(["111","111","111"],"通过此检验，仍待判断",teal)]):
    x=L+j*257
    for r,row in enumerate(vals):
        for b,v in enumerate(row):
            rect(x+21*b,626+r*21,20,20, col if v=="1" else "#E8EEF0")
            write(x+21*b+10,640+r*21,v,10,"title","#FFFFFF" if v=="1" else muted,.5)
    write(x+74,656,lab,11.3,"title",col)
para(719,"这两条必要条件都不能单独决定某个份数是否可行。当前证明也没有给出生成该对称所需的统一复合次数上界。",sz=11.5,lead=17,limit=739)
ref(761,"证明链     cancellation.md  ·  orientation.md  ·  motion-kernel.md  ·  finite-quotient.md")
c.showPage()

page(4,"04    复核与边界","怎样使用这份研究包","先核对题目允许哪些输入，再查相应的判据或运行程序。所有命令均从 decidability 目录执行。")
head(186,"给定运动时，肯定和否定都可有短证书")
para(214,"在离散运动群的分支中，程序按有限轨道建立精确覆盖表。核验器可以只读运动表和证书，独立检查几何剖分或局部覆盖矛盾。程序支持有理数和黄金比例生成的二次数域。",limit=257)
table(277,[177,62,width-239],[
 ("归档中的运动表","结果","核验内容"),
 ("icosa-five.json","有解","原型 10 个四面体，检查全部 50 个像"),
 ("cube-two-thirds.json","无解","一般轨道有 3 个目标点，无法两两配对")],rh=30,sz=10.75)
para(393,"第二例的正方体边长为 2，平移固定为 2/3。该否定只对这张表有效。程序返回 outside 表示超出离散判定范围，不能直接记作一般无解。",sz=11.5,lead=18,limit=415)
head(449,"何时出现不可判定性")
para(477,"若另给一个可变的多面体允许区域，要求至少一整份落在其中，手稿给出了从停机问题的归约。即使固定正方体和 12 份，这个变体也能编码计算。去掉额外输入后，普通正方体对任意份数都可等厚分层。",limit=523)
panel(544,89,"两处更正   ·   定理 K 与 Z","轴向方程退化时，只能推出两组位移互为相反数，不能把它们逐个置零。正十二、二十面体的部分偶数份共同轴问题仍未排除。该修订不影响第一页的半判定结论。",True)
head(670,"复现入口")
for j,(cmd,desc) in enumerate([("python3 -B verify.py --local","标准库核验，包含两份证书"),("python3 -B verify.py --z3","完整核验，另需 z3-solver 和附带的相邻程序")]):
    write(L,699+j*24,cmd,10.8,"Courier",ink)
    write(L+202,699+j*24,desc,10.8,"small",muted)
ref(761,"详见     README.md  ·  目录.md  ·  复核.md  ·  暂停记录.md     /     有限计算不能替代一般性证明")
c.showPage()
c.save()
