# Mathematical Soundness Proof — 81-Block Expanded $\mathcal{F}_6$ Flag-Algebra Architecture for $C_{96}$

## 1. Problem Definition and Extremal Reduction
Let $D = (V, A)$ be a finite simple oriented graph on $|V(D)| \ge 1$ vertices (no loops, no parallel arcs, no directed $2$-cycles) containing no directed triangle $C_3$, and let $\delta^+(D) := \min_{v \in V} d^+(v)$. Define
$$C_{96} := \sup \left\{ \frac{\delta^+(D)}{|V(D)|} : D \text{ finite simple } C_3\text{-free oriented graph},\ |V(D)| \ge 1 \right\}.$$
Note that iterated blow-ups of the directed $4$-cycle $C_4$ show $C_{96} \ge \frac{1}{3} > 0$.

Suppose for contradiction that $c := C_{96} \ge c^* > \frac{1}{3}$. By the standard blow-up and random/balanced out-edge trimming reduction (Razborov 2013; Hladký–Král'–Norin 2017, Lemma 2.1; Xiang 2026), there exists a convergent sequence of finite simple $C_3$-free oriented graphs $(D_k)_{k \ge 1}$ with $|V(D_k)| \to \infty$ and $\max_{v \in V(D_k)} \left| \frac{d^+_{D_k}(v)}{|V(D_k)|} - c \right| \le \varepsilon_k \to 0$ uniformly over all $v \in V(D_k)$, yielding a flag-algebra homomorphism $\phi \in \mathrm{Hom}^+(\mathcal{A}, \mathbb{R})$ such that:
1. **Exact out-regularity**: For almost every vertex $r$, the out-degree density satisfies $\alpha(r) = c$, hence $\llbracket F \cdot (\alpha - c) \rrbracket_\lambda = 0$ for all $F \in \mathcal{F}_5^\lambda$ (1,429 linear equalities).
2. **Universal induced-subgraph upper bound**: For every finite $k$ and **every** nonempty vertex subset $U \subseteq V(D_k)$, the induced subgraph $D_k[U]$ is a finite simple $C_3$-free oriented graph, hence by the definition of $c = C_{96} = \sup$,
$$\delta^+(D_k[U]) \le c \cdot |U|.$$
3. **Published feedback arc set theorem (`[CKLS2015]`)**: By Chen–Karson–Liu–Shen (*Electronic Journal of Linear Algebra* **29** (2015), 252–264), every finite simple $C_3$-free oriented graph $H$ satisfies $\mathrm{fas}(H) \le \beta \cdot \bar{m}(H)$ with $\beta = \frac{1077}{1250} = 0.8616$, where $\bar{m}(H)$ is the number of unordered non-adjacent vertex pairs of $H$. Since any topological ordering after deleting a feedback arc set forces $\mathrm{fas}(H) \ge \binom{\delta^+(H)+1}{2} \ge \frac{1}{2}\delta^+(H)^2$, we obtain $\delta^+(H)^2 \le \beta \cdot (2\bar{m}(H))$.

## 2. Pointwise Nonnegative Induction Weights (All Globally Affine in $c$)
For any rooted type $\sigma$ with root vertex set $R_\sigma$ embedded into $D_k$ and any nonempty subset $U \subseteq V(D_k)$ (defined purely by adjacencies to $R_\sigma$), let $N \subseteq V(D_k) \setminus U$ be a set of vertices that **cannot** receive any out-edge from any vertex $x \in U$, and set $R := V(D_k) \setminus (U \cup N)$.

**Lemma (Universal Partition Inequality).** Whenever $U \neq \emptyset$ and $N^+(x) \cap N = \emptyset$ for all $x \in U$,
$$|R| - c(|R| + |N|) \ge -\varepsilon_k |V(D_k)|,$$
where the error bound $-\varepsilon_k |V(D_k)| = o(|V(D_k)|)$ holds **uniformly** over all embeddings $\theta : R_\sigma \hookrightarrow V(D_k)$.
*Proof.* Pick $x \in U$ minimizing $d^+_{D_k[U]}(x)$. By property (2), $d^+_{D_k[U]}(x) \le c|U|$. Since $N^+(x) \cap N = \emptyset$, we have $N^+(x) \subseteq U \cup R$, so
$$(c - \varepsilon_k)|V(D_k)| \le d^+_{D_k}(x) \le c|U| + |R| = c(|V(D_k)| - |R| - |N|) + |R|.$$
Rearranging gives $(1 - c)|R| - c|N| = |R| - c(|R| + |N|) \ge -\varepsilon_k |V(D_k)|$. Furthermore, since $|R_\sigma| \le 5 = O(1)$, restricting the counts $|U|, |N|, |R|$ to non-root vertices $w \in V(D_k) \setminus R_\sigma$ alters $(1-c)|R| - c|N|$ by at most $|R_\sigma| = O(1)$, preserving the uniform bound $\ge -(\varepsilon_k + |R_\sigma|/|V(D_k)|)|V(D_k)|$. Multiplying pointwise by any bounded nonnegative functional $(v^T \mathcal{F})^2 \ge 0$, averaging over all embeddings $\theta$, and taking $k \to \infty$ yields $\llbracket (v^T \mathcal{F})^2 \cdot f \rrbracket_\sigma \ge 0$ in the flag-algebra limit. $\square$

Applying the Lemma yields five pointwise-nonnegative, globally affine ($f''(c) = 0$) 1-vertex extension weights $f(w)$:

### 2.1 Single-Vertex Pointwise Induction $f(\lambda_u)$ (`flam` & `lam_33_flam`)
For any single root vertex $u \in R_\sigma$:
- Take $U = N^+(u)$, $N = N^-(u)$, $R = V \setminus (N^+(u) \cup N^-(u))$ (non-neighbors of $u$, plus $u$).
- **Nonemptiness of $U$**: $d^+(u) = (c + o(1))|V| > 0 \implies U \neq \emptyset$ unconditionally.
- **No edges $U \to N$**: If $x \in N^+(u)$, $y \in N^-(u)$, and $x \to y$, then $u \to x \to y \to u$ is a directed $C_3$, impossible.
- **Weight**: $f(\lambda_u)(w) = 0$ if $u \to w$; $-c$ if $w \to u$; $1 - c$ otherwise.
- **New PSD blocks enabled**:
  - **14 symmetry-distinct order-6 $t_3$ WSOS blocks** `t3_{t}_flam_{a}` ($a \in \{0,1,2\}$ up to $\mathrm{Aut}(\sigma_t)$): $\llbracket (v^T \mathcal{F}_4^{\sigma_t})^2 \cdot f(\lambda_{r_a}) \rrbracket_{\sigma_t} \ge 0$.
  - **1 order-6 1-root $\lambda$ WSOS block** `lam_33_flam` ($14 \times 14$): $\llbracket (v^T \mathcal{F}_3^{\lambda})^2 \cdot f(\lambda_{r_0}) \rrbracket_\lambda \ge 0$ (total $1 + 2 + 2 + 1 = 6$ vertices; genuinely independent of all $t_3$ WSOS blocks because each factor squares 2-non-root flags in $\mathcal{F}_3^\lambda$).

### 2.2 Directed-Edge Intersection Induction $f(\beta_{u \to v})$ (`fbeta`)
For any directed edge $u \to v$ inside $R_\sigma$:
- Take $U = N^+(u) \cap N^+(v)$, $N = N^-(u) \cup N^-(v)$, $R = V \setminus (U \cup N)$.
- **No edges $U \to N$**: If $x \in N^+(u) \cap N^+(v)$ and $y \in N^-(u)$ (resp. $N^-(v)$), then $x \to y$ creates $u \to x \to y \to u$ (resp. $v \to x \to y \to v$), a directed $C_3$.
- **Case $U \neq \emptyset$**: Lemma gives $(1-c)|R| - c|N| \ge o(|V|)$.
- **Case $U = \emptyset$**: Consider $N^+(v)$. Since $u \to v$, no vertex $w \in N^+(v)$ can satisfy $w \to u$ (else $u \to v \to w \to u$ is $C_3$) or $w \to v$ (no $2$-cycles). Thus $N^+(v) \cap N = \emptyset$, so $N^+(v) \subseteq U \cup R = R$. Therefore $|R| \ge |N^+(v)| = (c + o(1))|V| = c(|R| + |N|) + o(|V|)$, giving $(1-c)|R| - c|N| \ge o(|V|)$ even when $U = \emptyset$!
- **Weight**: $f(\beta_{u \to v})(w) = 0$ if $u \to w$ and $v \to w$; $-c$ if $w \to u$ or $w \to v$; $1 - c$ otherwise.
- **New PSD blocks enabled**: Completes all **8 symmetry-distinct** directed-edge `fbeta` blocks across `t3_0..5` by adding the **3 omitted symmetry-distinct edges**: `t3_1_fbeta_1to2` (edge $1 \to 2$ in $\sigma_1 = \{1\to 2\}$), `t3_5_fbeta_0to1` ($0 \to 1$), and `t3_5_fbeta_1to2` ($1 \to 2$ in the transitive triangle $\sigma_5 = \{0\to 1, 0\to 2, 1\to 2\}$).

### 2.3 Sink Triple Intersection Induction $f(\sigma)$ (`fsig`)
For the two 3-vertex types with a sink vertex $r_2$ (`t3_2`: $0\to 2, 1\to 2$; `t3_5`: $0\to 1, 0\to 2, 1\to 2$):
- $U = N^+(r_0) \cap N^+(r_1) \cap N^+(r_2)$, $N = N^-(r_0) \cup N^-(r_1) \cup N^-(r_2)$, $R = V \setminus (U \cup N)$.
- Identical proof: if $U = \emptyset$, then $N^+(r_2) \cap N = \emptyset$ (since $r_0 \to r_2$ and $r_1 \to r_2$), hence $|R| \ge |N^+(r_2)| = (c+o(1))|V|$. (2 original `[Xia2026b]` blocks.)

### 2.4 Union-of-Out-Neighborhoods Induction $f_\cup(S)$ (`fcup2` & `fcup3` — Brand New!)
For **any** nonempty subset of roots $S \subseteq R_\sigma$ of size $|S| \in \{2, 3\}$ (whether edges exist among $S$ or not!):
- Take $U = \bigcup_{r \in S} N^+(r)$, $N = \bigcap_{r \in S} N^-(r)$, $R = V \setminus (U \cup N)$.
- **Disjointness $U \cap N = \emptyset$**: If $w \in N$, then $w \to r$ for all $r \in S$, so $r \not\to w$ for all $r \in S$ (no $2$-cycles), hence $w \notin U$.
- **Unconditional nonemptiness of $U$**: Since $S \neq \emptyset$, pick any $r \in S$; $d^+(r) = (c + o(1))|V| > 0$, hence $U \supseteq N^+(r) \neq \emptyset$ **always** (no $U = \emptyset$ case exists!).
- **No edges $U \to N$**: Let $x \in U$ and $y \in N$. By definition of $U$, there exists $r \in S$ with $r \to x$. By definition of $N$, $y \to r$. Thus $x \to y$ would create the directed triangle $r \to x \to y \to r$, impossible!
- **Weight**: By the Lemma, $(1 - c)|R| - c|N| \ge o(|V|)$ holds **pointwise for every copy of $\sigma$**, where $f_\cup(S)(w) = 0$ if $\exists r \in S: r \to w$; $-c$ if $\forall r \in S: w \to r$; $1 - c$ otherwise.
- **New PSD blocks enabled**: All **20 symmetry-distinct** order-6 full-dimension unrestricted Volec WSOS blocks across `t3_0..5` (**14 pair blocks `fcup2`** + **6 triple blocks `fcup3`**):
  - `t3_0` ($\mathrm{Aut} = S_3$): `01`, `012` (2 blocks)
  - `t3_1` ($\mathrm{Aut} = \{e\}$): `01`, `02`, `12`, `012` (4 blocks)
  - `t3_2` ($\mathrm{Aut} = \langle(0\,1)\rangle$): `01`, `02`, `012` (3 blocks)
  - `t3_3` ($\mathrm{Aut} = \{e\}$): `01`, `02`, `12`, `012` (4 blocks)
  - `t3_4` ($\mathrm{Aut} = \langle(0\,1)\rangle$): `01`, `02`, `012` (3 blocks)
  - `t3_5` ($\mathrm{Aut} = \{e\}$): `01`, `02`, `12`, `012` (4 blocks)

### 2.5 Linear Induction (`ind4_q`, `t4_sink`, `p5`, `cond3`) and `[CKLS2015]` AM-GM Cones
The remaining linear inequalities and second-order cones in the certificate follow from the same partition argument and property (3):
- **Order-4 and Order-5 Sink Induction (`ind4_q`, `t4_sink`, `p5`)**: For any rooted type $\sigma$ on $k \in \{4, 5\}$ vertices containing a sink $r_s \in R_\sigma$ (all other roots $r \in R_\sigma \setminus \{r_s\}$ satisfy $r \to r_s$), set $U = \bigcap_{r \in R_\sigma} N^+(r)$, $N = \bigcup_{r \in R_\sigma} N^-(r)$, and $R = V \setminus (U \cup N)$. As in Sections 2.2–2.3, there are no edges $U \to N$ (preventing $C_3$), and if $U = \emptyset$, then $N^+(r_s) \cap N = \emptyset$ (preventing $2$-cycles at $r_s$ and $C_3$ through $r \to r_s \to w \to r$), hence $|R| \ge |N^+(r_s)| \ge (c - \varepsilon_k)|V|$. Thus $(1-c)|R| - c|N| \ge -\varepsilon_k |V|$ holds pointwise for every copy of $\sigma$, justifying the nonnegative linear induction constraints `ind4_q` ($k=4$, lifted from $\mathcal{F}_5$), `t4_sink` ($k=4$, multiplied by any $F \in \mathcal{F}_5^\sigma$), and `p5` ($k=5$, 32 in-degree-4 order-5 types).
- **Conditional Induction (`cond3`)**: For any 3-vertex type $\sigma_t$ ($t \in \{0,\dots,5\}$) and any nonempty collection of root in-edge masks $\mathcal{B}$, define $T \subseteq \mathcal{F}_4^{\sigma_t}$ as the subset of 1-vertex extensions $x$ whose root out-neighborhood intersects every $B \in \mathcal{B}$, and let $R \subseteq \mathcal{F}_4^{\sigma_t} \setminus T$ consist of non-$T$ types $y$ that can legally receive an edge from at least one $x \in T$ without creating a $C_3$ through the roots (so $N = \mathcal{F}_4^{\sigma_t} \setminus (T \cup R)$ has no edges from $T$). On any embedding where $U_T = \emptyset$, multiplying by any indicator flag $h \in T$ evaluates identically to $0$; on embeddings where $U_T \neq \emptyset$, the Universal Partition Lemma yields $(1-c)|R| - c|N| \ge -\varepsilon_k |V|$, so $\llbracket h \cdot ((1-c)\mathbf{1}_R - c\mathbf{1}_N) \rrbracket_{\sigma_t} \ge 0$ unconditionally.
- **`[CKLS2015]` AM-GM Feedback-Arc-Set Cones (`ckls_g2`, `ckls_g3`)**: For any sink-rooted type $\sigma$ ($|R_\sigma| \in \{1, 2, 3, 4\}$: $\lambda$, $\beta$, `t3_2`, `t3_5`, and the 6 sink $t_4$ types), let $U = \bigcap_{r \in R_\sigma} N^+(r)$, $N = \bigcup_{r \in R_\sigma} N^-(r)$, $R = V \setminus (U \cup N)$, and let $X := 2\bar{m}(D_k[U]) / |V|^2$ be the density of unordered non-adjacent pairs inside $U$ (represented by the flag $\bar{\chi}_\sigma$) and $Y := (c|V| - |R|)/|V| = c - \rho_R$. When $U \neq \emptyset$, any vertex $x \in U$ minimizing $d^+_{D_k[U]}(x)$ satisfies $d^+_{D_k[U]}(x) \ge d^+_{D_k}(x) - |R| \ge (Y - \varepsilon_k)|V|$, so property (3) gives $\beta X \ge \max(0, Y - \varepsilon_k)^2$. When $U = \emptyset$, the sink fallback gives $|R| \ge |N^+(r_s)| \ge (c - \varepsilon_k)|V|$, so $Y \le \varepsilon_k$ and $\beta X = 0 \ge \max(0, Y - \varepsilon_k)^2$ still holds! Therefore, for any nonnegative reals $(p, w, \mu)$ with $4pw \ge \mu^2$, the AM-GM inequality yields
$$p \beta + w X - \mu Y \ge 2\sqrt{p w \beta X} - \mu \max(0, Y) \ge \mu\bigl(\sqrt{\beta X} - \max(0, Y)\bigr) \ge -\mu \varepsilon_k.$$
Multiplying pointwise by any nonnegative indicator flag $g \in \mathcal{F}_{4}^{\sigma}$ (for `ckls_g2`, 236 cones) or $1_\sigma$ (for `ckls_g3`, 6 sink $t_4$ cones) and taking $k \to \infty$ gives a valid globally affine constraint in $c$ (since $Y = c - \rho_R$ is affine in $c$, while $p\beta$ and $wX$ are $c$-independent).

## 3. Global Affine Monotonicity ($F''(c) \equiv 0$)
Every term in the certificate (all 35 `f6_sos` + 1 `f5_lam` + 45 `f6_wsos` = **81 PSD blocks**, all 1,429 out-regularity equations, all 4,549 `lin_f6` + 986 `lin_f5` linear induction inequalities, and all 242 `[CKLS2015]` AM-GM cones) is strictly affine in $c$:
$$F(c, H_h) = A(H_h) + c \cdot B(H_h), \qquad F''(c, H_h) \equiv 0.$$
Therefore, verifying in exact arbitrary-precision integers (zero floating-point arithmetic) that
1. Every active PSD block has an exact integer Cholesky factor $L$ with $L_{ii} \ge 1$ passing exact rational $LDL^T$ and Sylvester positive-definiteness;
2. Every active CKLS cone satisfies exact integer $p, w, \mu \ge 0$ and $4pw \ge \mu^2$ with $\beta \ge 1077/1250$;
3. Every linear induction multiplier is a nonnegative integer;
4. For **all 6,583** isomorphism classes $H_h \in \mathcal{F}_6$, $F(c^*, H_h) < 0$ and $B(H_h) = F'(c^*, H_h) \le 0$,

implies $F(c, H_h) \le F(c^*, H_h) < 0$ for **all** $c \ge c^*$ and all $H_h \in \mathcal{F}_6$, yielding $0 \le F(C_{96}, \phi) = \sum_{h} \phi(H_h) F(C_{96}, H_h) < 0$, contradiction. Hence $C_{96} < c^*$ strictly, and consequently every finite simple oriented graph on $n \ge 1$ vertices with $\delta^+(D) \ge c^* n$ contains a directed triangle $C_3$. $\blacksquare$
