---
by: UknownPerson
by_id: 60729484
ai: GPT-6 (Codex)
decided: human
at: 20261227-042132
from: color-categories
uses: []
title_en: Do people name colors more precisely when those colors often occur on objects?
call: yes
ongoing: yes
---

# 经常出现在物体上的颜色，人们会分得更细吗？

## 背景

设想两对颜色，人眼分辨它们的难度相近。一对常出现在需要指认的物体上，另一对多见于背景。如果日常交流影响颜色分类，前一对会更常得到不同的名字吗？

## 待解决

先固定一组颜色对和视觉色差指标。用与命名回答无关的图片统计，估计每种颜色在前景物体和背景中所占的比例。可参考 [Gibson 等（2017）的研究材料](https://github.com/languageMIT/color)中的 `foreground_background_pixels.csv`。先核实颜色坐标和使用条件。不能可靠匹配的颜色对要单列。

比较两个模型。第一个用色差、明度和彩度预测课题中的 D，第二个只多加一个预先定义的前景频率指标。在相同的留出语言上，先按语言计算平均绝对误差，再给每种语言同样的权重。把频率指标在色差相近的颜色对之间打乱，检验改进是否仍然出现。

## 研究要求

报告匹配范围、样本量和误差变化。色差指标只是辨别难度的估计。图片中的出现频率也只是交流需求的一种估计，要说明图片来源可能偏向哪些环境。不得从待预测的命名结果反推需求。若改进只出现在训练数据上，也应报告。
