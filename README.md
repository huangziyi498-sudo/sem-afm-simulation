# SEM → AFM-style simulation

**仅限非商业用途 · Noncommercial use only**

未经权利人事先书面授权，禁止商业使用，包括收费服务、商业产品集成及商业研发。非商业复制、修改和分发须保留版权声明和[许可证](LICENSE)，修改版须说明改动并沿用相同条款。此前已按 MIT 发布的版本仍适用原许可。

Codex skill + Python CLI for **illustrative** 2D and 3D relief plots from SEM contrast. A single SEM image does not establish surface height. Z values are synthetic. Do not report these plots as measured AFM.



## 使用

使用 Python 3.10+。将仓库克隆到 Codex 的 skills 目录，或直接在仓库中运行命令。

~~~sh
git clone https://github.com/huangziyi498-sudo/sem-afm-simulation.git
cd sem-afm-simulation
python -m pip install -r requirements.txt
python scripts/render.py --demo --height 15 --out example
~~~

在 Codex 中输入「用 $sem-afm-simulation 处理框选区域，输出二维、三维模拟图和 GSF」。提供带标尺的原图、区域及模拟高度。助手制作主体蒙版。详见 [完整 SOP 与参数示例](SKILL.md)。

XY 按给定比例尺换算。Z 是逐图对比度映射的教学假设。示例完全由数学函数生成。每次运行请指定新目录，输出以 simulation 命名并带模拟元数据的 PNG、剖面 CSV、矩阵 NPY、Gwyddion GSF 和 JSON 处理记录。脚本在本地运行，无需上传样品。

剖面窗口长度为指定模拟高度的两倍，沿取线方向以目标两侧边界的中点居中。--line 指定穿过单个目标的参考线，实际箭头、CSV 和剖面共用调整后的端点。窗口越界或两端无法落在背景时，重新选择区域或分支，保留原横向标定。边缘使用五次平滑过渡，剖面使用双三次插值。
