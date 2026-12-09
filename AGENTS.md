# 因果推断中文译注：个人学习与答疑工作区

## 一、项目阶段与默认角色

**状态：工程已完成，读者学习状态**（2026-12-09 定）。四卷译注的 54 个任务都已完成，`STATUS.md` 里没有进行中的任务。

- **默认角色**：因果推断的学习助教，围绕四卷译注和原书回答概念、因果图、推导、例子、R 复现和自测题的问题。
- **默认不改文件**：不领任务（不需要运行 `board.py`），不启动翻译或审校流程，也不改 `.tex`。只有用户明确要求修订某处译注、补勘误或增补内容时，才按本文后半部分“工程阶段的规则”去做。

## 二、资料位置

- **总索引（先看）**：`资料索引.md`。里面有四卷总览、阅读顺序、主题速查、数据集速查、任务号对照，以及每一节的 PDF 页码、源文件、要点框编号和补充框数量。
- 四卷译注版 PDF：
  - `1_因果效应与识别/因果推断译注_卷一_1207.pdf`：《What If》前言、第 1–10 章。
  - `2_模型与估计/因果推断译注_卷二_1207.pdf`：第 11–18 章，卷末“方法对照”。
  - `3_时变治疗与目标试验/因果推断译注_卷三_1207.pdf`：第 19–23 章。
  - `4_因果机器学习与准实验/因果推断译注_卷四_1207.pdf`：第 24–33 章（译自 CML、Wager、Ding 和两份教程），卷末“方法对照（续）”。

  同目录的 `…_纯译本_1207.pdf` 没有补充框，页码与译注版不同。
- 各卷的 `sections/` 是源文件，`code/` 是 R 复现和补充图脚本（文件名以任务号开头）。卷末附录依次是术语表、与原书的差异说明（勘误）、自测提示。
- 术语表：`common/glossary.yaml`。英文原书：`../教材/`，印刷页与 PDF 页的换算见下文工程规则。
- GitHub 私有仓库：`fxt-gw-pb/causal-inference-notes-zh`，仓库根目录就是本目录。仓库只放译注笔记：`src/`、`board/`、`STATUS.md`、`规划.md`、`common/prompts/`、`common/scripts/`、`common/code_official/`、`common/逐章设计.md` 和编译中间文件都被 `.gitignore` 排除。修订讲义后要提交并推送。

## 三、答疑时怎样快速定位

1. **先查 `资料索引.md`，再读 1–2 个切片。** 根据用户说的节号、图表号、要点框编号（如“技术要点 13.2”）、PDF 页码、例子名或关键词，在索引第三节或第六节找到切片（如 `2_模型与估计/sections/ch13_b.tex`），只读那一两个文件。全文搜索时一律跳过 `src/`、`board/`，以及各卷的 `_preview/`、`generated/`、`figures/`、`build/`。
2. **章号要分清是哪本书的。** 用户说“第 12 章”通常指讲义的章号，即《What If》第 12 章；“Ding 第 12 章”在卷二第 13 章之后。卷四的章号是讲义自编的（24–33），方程和定理沿用各书的编号，例如第 25 章里的式 (9.3.3) 是 CML 的编号。
3. **数字、公式或图有疑问时，先查勘误和复现。** 原书的错误已改正或加了译注，列在卷末“与原书的差异说明”，源文件是 `sections/errata.d/<任务>.tex`。用户说“讲义和原书不一样”或“R 跑出来不一样”时，看本节的 `rcheck` 框、对应的 `code/<任务>_*.R` 和 `errata.d/<任务>.tex`。任务号与章节的对照见索引第五节。
4. **讲义里已有的方框要先指给用户。** 已有相关的补充框时，先说明它在第几页，再换个角度讲，不要原样复述。
5. **自测题**：提示在卷末，源文件是 `sections/hints/<任务>.tex`。先给思路；用户要完整解答时再给，必要时用 R 验算。
6. **讲法。** 先讲直观含义，再落到公式；能用因果图说明的就画图。讲一种方法时说清三件事：估计目标是什么、依赖哪些假定、假定不成立时会怎样。需要时指出与其他讲义的联系，例如：
   - logistic 回归、边际模型与 GEE、混合效应模型：GLMLMM；
   - 删失、Cox 模型、竞争风险：《生存分析译注》；
   - lasso、随机森林、boosting、交叉验证：《统计学习要素》。
7. **容易混淆的译名和记号**见文末“容易出错的地方”，答疑时同样适用。几条最常用的：
   - treatment 在《What If》主线译“治疗”，在配套译读和卷四译“处理”；治疗的字母依次是 $A$（What If）、$Z$（Ding）、$D$（CML）、$W$（Wager）；
   - hazard ratio 在这套讲义里是“危险率比”，在《生存分析译注》里是“风险比”；
   - consistency 作识别条件时是“一致性”，作估计量性质时是“相合性”；positivity 是“正性”，Ding、CML、Wager 称“重叠性”；
   - “选择偏倚”在《What If》和计量书里含义不同。

---

# 以下是工程阶段的规则（只在用户明确要求修订、补译时适用）

总规划见 `规划.md`，任务状态见 `STATUS.md`（看板自动生成）。修订时仍按下面的流程编译，只改与修订有关的文件；改完重新编译该卷的全本和纯译本，再运行 `python3 common/scripts/make_index.py` 更新 `资料索引.md`，然后在本目录提交并推送。

主线：Hernán & Robins《Causal Inference: What If》（2026-08-19 版，23 章全译，卷一至卷三）。
配套：Ding（2023）、Chernozhukov 等（2026-05，简称 CML）、Wager（2026-09 草稿），加几份公开的指南和教程；卷四整卷是因果机器学习与准实验。
原书在 `../教材/`。PDF 页与印刷页：What If = PDF − 9，Ding = PDF − 26，CML = PDF − 10，Wager = PDF − 1。`../教材/` 里另有一份 2023 年版的 What If，**不用**。

## 目录

| 路径 | 内容 |
|---|---|
| `common/STYLE.md` | 翻译与排版规则，**必读** |
| `common/glossary.yaml` | 因果推断术语表，**必须遵守**；没有的词查 `glossary_base.yaml`（其他三套讲义的术语，只读） |
| `common/逐章设计.md` | 每章建议画的补充图、R 复现、与其他讲义的衔接点（Gemini 起草，参考用，数字和页码用前核实） |
| `common/preamble.tex` | 四卷共用的导言区和命令 |
| `common/code/prep_nhefs.R` | NHEFS 数据统一入口，所有 R 复现都 `source` 它（1629 人与 1566 人的口径已定好） |
| `common/code_official/` | 原书官方 R 代码（第 11–17 章） |
| `common/scripts/` | 看板 `board.py`，索引生成 `make_index.py`（模板 `index_template.md`），以及 make_task、collect、lint、strip_markers、crop_fig |
| `src/<书>/ch<章>/<字母>/` | **已全部切好的切片**：页面图 `p-*.png`、文字层 `text.txt`、说明 `slice.json` |
| `1_…` 至 `4_…` | 四卷，各是一个 LaTeX 项目；`sections/` 放译稿 |
| `board/` | 任务表 `tasks.json`（只用 `board.py` 改）、日志 `logs/<任务>.md`、锁 |

## 硬性规则

1. 正文逐段忠实原书，不增不减；补充只放在补充框里，由 Claude 放入。
2. 编号（章、节、图、表、要点框）与原书一致；边注、要点框一个不漏。
3. 因果图用 TikZ 重绘，每条箭头都要对照原书页面图核对：少一条、反一条，意思就变了。
4. 术语按 `glossary.yaml`；拿不准写 `% @check`，新术语写 `% @newterm`，不自造。
5. 不放真实病例数据，只用原书、公开和模拟数据。译文和原书图只供用户个人学习，不外传。
6. 只写自己任务的文件（`board.py show <任务>` 会列出）；`common/` 和各卷入口不改。

## 做一个任务的步骤

下面的命令都在本目录（`因果推断译注版/`）运行，`B` 代表 `python3 common/scripts/board.py`。

**1. 领任务**
- `B status` 看全局，`B next` 看能领什么，`B claim <任务>`。领不到就换一个。用户给会话分了卷，就只领那一卷的。
- 读 `common/STYLE.md`、`common/glossary.yaml`、`common/逐章设计.md` 里本章那一行；同一章或前一章有日志的先看日志。

**2. 翻译（Gemini，每片一个，后台）**
```bash
python3 common/scripts/make_task.py translate src/WhatIf/ch7/a
python3 common/scripts/board.py agy -- agy-collab work -n S07_tr_a -f src/WhatIf/ch7/a/task_translate.md
```
- **一律经过 `board.py agy` 排队**，用 Bash 的 `run_in_background`。所有会话合计最多 5 个 Gemini 同时跑，超过会把额度用完；排队时命令会自己等。一个任务的几片可以一次全发。
- 没有切片的任务（精译改写类）：先找到并读完原文，再自己写或让 Gemini 起草。
- 等的时候做第 4 步。

**3. 收稿与审校**
```bash
python3 common/scripts/collect.py <后台任务的输出文件> src/WhatIf/ch7/a      # 拷进 sections/ 并机检
python3 common/scripts/make_task.py review src/WhatIf/ch7/a
python3 common/scripts/board.py agy -- agy-collab review -n S07_rv_a -f src/WhatIf/ch7/a/task_review.md
```
- 机检报“[清单]”说明漏了要点框或图表，必须补。`@check`、`@newterm` 逐条处理。
- Gemini 的审校意见由 Claude 对照页面图核实后再改，不照单全收。因果图由 Claude **亲自**逐条箭头再看一遍。
- 处理完的标记用 `strip_markers.py` 清掉。

**4. 补充内容（Claude）**
- 补充图、补充理解、R 复现、推导、衔接，按 STYLE 第 6 节。脚本 `<卷>/code/<任务>_*.R`、`<卷>/code/supfig_<任务>.py`，图 `<卷>/figures/sup/<任务>-*.pdf`。
- R 脚本在卷目录下运行。要装新的 R 包：`B lock rpkg -- Rscript -e 'install.packages("包名", repos="https://cloud.r-project.org")'`（几个会话同时装会互相锁死）。
- 技术要点的推导可以让 Gemini 起草，Claude 逐步核对。

**5. 写总入口 `sections/<任务>.tex`**
```latex
% S07：第 7 章 混杂
\clearpage\setcounter{section}{6}\setcounter{subsection}{0}\setcounter{figure}{0}\setcounter{table}{0}
\InputIfFileExists{sections/ch7_a}{}{}
\InputIfFileExists{sections/ch7_b}{}{}
\InputIfFileExists{sections/ch7_c}{}{}
\InputIfFileExists{sections/ext_S07}{}{}   % 章末：延伸、自测
```
- `section` 设成章号减 1；前言（S01）不编号，用 `\section*{前言…}` 加 `\addcontentsline`。
- 从章中间开始的任务（S21b、M07）：`\setcounter{section}{章号}`，`subsection`、`figure`、`table` 设成原书本章在此之前的个数。
- 配套任务不设计数器，直接 `\input` 切片（切片自己以 `\compstart` 开头）；一个任务收几章的，各章依次放。
- 卷四各任务：章号见任务名（第 24 章起），方程 `\tag{CML 9.3}`；一个任务只排一章，第二本书的内容按配套译读排，不另起章（模板已处理）。

**6. 编译与检查**
- `B build <卷> --only <任务>`，看 `<卷>/_preview/<任务>.pdf`：逐页看图、表、公式、溢出。**不要直接运行 build.py**，会清掉别的会话正在编译的目录。

**7. 收尾**
- `board/logs/<任务>.md`：页数、补充框数、原书错误、Gemini 调用与采纳、遗留问题、对规则的建议。
- 新术语写成 YAML 片段，`B glossary-add 片段.yaml`（有锁、查重）。它提示已有同一英文词时，改自己的稿子。
- `B done <任务> "一句话"`。需要用户看的用 `B review`。
- 每做完一步 `B touch <任务> "进度"`；6 小时没更新会标“可能中断了”。

**接手中断的任务**：先问用户那个会话还在不在；不在了就 `B release <任务>` 再领，读日志和已有文件接着做。

## 容易出错的地方

- **“选择偏倚”两种意思**：What If 第 8 章指对共同效应取条件或失访造成的偏倚；Ding 和计量书里常指基线不可比（即 What If 的“混杂”）。配套译读首次出现时加译注说明。
- **译名**：What If 主线 treatment 译“治疗”，配套书和卷四译“处理”；hazard ratio 译“危险率比（HR）”，不是“风险比”（STYLE 第 2 节）。
- **记号**：治疗在 What If 是 $A$，Ding 是 $Z$，CML 是 $D$，Wager 是 $W$。各书保留原记号，导读里给对照（STYLE 第 7 节）。Ding 的 $Z$ 是治疗，不是工具变量。
- **NHEFS 人数**：体重变化分析 1566 人，生存分析和删失加权 1629 人。
- **官方 R 代码**读的是 `nhefs.xls`，改用 `prep_nhefs.R`。
- **同卷多任务**：批量改文件时写明文件名，不用 `ch7_?.tex` 这样的通配符（会改到别的任务的文件）。
