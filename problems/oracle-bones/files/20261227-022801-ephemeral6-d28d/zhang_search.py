#!/usr/bin/env python3
"""在张宇卫 2022 PDF（自行下载，不随附件提供）的抽取文字中检索关键词，输出页码（印本页 = PDF 页序 + 167）和上下文。
需要 PyMuPDF（第三方库）。用法：python -I zhang_search.py 01_040_003_01_05.pdf
注意：抽取文字会丢失造字（如“𢀛”），检索结果必须再看页面图像确认。"""
import re, sys
import fitz  # PyMuPDF

sys.stdout.reconfigure(encoding="utf-8")
doc = fitz.open(sys.argv[1])
print("PDF 页数", doc.page_count)
for pat in ["帚", "婦", "戎于", "不戎", "不其戎", "弗戎", "（勿）戎"]:
    hits = 0
    for i, page in enumerate(doc):
        t = page.get_text().replace("\n", "")
        for m in re.finditer(re.escape(pat), t):
            hits += 1
            print(f"{pat}\t印本第 {i + 167} 页\t{t[max(0, m.start() - 22):m.end() + 14]}")
    print(f"== {pat} 共 {hits} 处")
