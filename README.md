# SEM → AFM-style simulation

Codex skill + Python CLI for **illustrative** 2D and 3D relief plots from SEM contrast. A single SEM image does not establish surface height. Z values are synthetic. Do not report these plots as measured AFM.

![Synthetic example](demo.png)

## 使用

使用 Python 3.10+。将仓库克隆到 Codex 的 skills 目录，或直接在仓库中运行命令。

~~~sh
git clone https://github.com/huangziyi498-sudo/sem-afm-simulation.git
cd sem-afm-simulation
python -m pip install -r requirements.txt
python scripts/render.py --demo --out example
~~~

在 Codex 中输入「用 $sem-afm-simulation 处理框选区域，输出二维、三维模拟图和 GSF」。提供原图、区域和原图上的比例尺。单主体模式另需裁剪区蒙版。详见 [完整 SOP 与参数示例](SKILL.md)。

XY 按给定比例尺换算。Z 是逐图对比度映射的教学假设。示例完全由数学函数生成。每次运行请指定新目录，输出含模拟标识的 PNG、Gwyddion GSF 和 JSON 处理记录。脚本在本地运行，无需上传样品。

MIT License
