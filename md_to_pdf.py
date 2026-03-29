"""Convert README.md to PDF: pandoc (syntax highlight) → HTML → Playwright → PDF."""
import asyncio
import subprocess
import re
from pathlib import Path


async def md_to_pdf():
    src = Path("README.md").read_text(encoding="utf-8")

    # Convert <img> HTML tags to markdown syntax so pandoc can embed them
    def img_to_md(m):
        tag = m.group(0)
        s = re.search(r'src="([^"]+)"', tag)
        a = re.search(r'alt="([^"]+)"', tag)
        return f'![{a.group(1) if a else ""}]({s.group(1) if s else ""})'

    src = re.sub(r'<img\s+[^>]+>', img_to_md, src)

    tmp_md = Path("/tmp/readme_for_pdf.md")
    tmp_md.write_text(src, encoding="utf-8")

    # Use pandoc to produce standalone HTML with syntax highlighting
    result = subprocess.run(
        [
            "pandoc", str(tmp_md),
            "--standalone",
            "--syntax-highlighting=tango",
            "--resource-path=.",
            "--embed-resources",
            "-t", "html5",
            "-o", "/tmp/readme_highlighted.html",
        ],
        capture_output=True, text=True,
        cwd=str(Path.cwd()),
    )
    if result.returncode != 0:
        print("pandoc stderr:", result.stderr)
        return

    # Inject CJK font + table styling into the HTML
    html = Path("/tmp/readme_highlighted.html").read_text(encoding="utf-8")
    extra_css = """
    <style>
    body { font-family: "Droid Sans Fallback", "Noto Sans CJK SC", sans-serif;
           max-width: 920px; margin: auto; padding: 20px; font-size: 13px; line-height: 1.6; }
    table { border-collapse: collapse; width: 100%; margin: 0.8em 0; }
    th, td { border: 1px solid #ccc; padding: 5px 8px; text-align: left; font-size: 12px; }
    th { background: #f0f0f0; }
    img { max-width: 100%; height: auto; }
    blockquote { border-left: 4px solid #ddd; margin: 1em 0; padding: 0.5em 1em; color: #444; }
    pre { font-size: 12px; }
    h1 { border-bottom: 2px solid #eee; padding-bottom: 0.3em; }
    h2 { border-bottom: 1px solid #eee; padding-bottom: 0.3em; }
    </style>
    """
    html = html.replace("</head>", extra_css + "\n</head>")
    Path("/tmp/readme_highlighted.html").write_text(html, encoding="utf-8")

    # Playwright: HTML → PDF
    from playwright.async_api import async_playwright

    async with async_playwright() as p:
        browser = await p.chromium.launch()
        page = await browser.new_page()
        await page.goto(
            Path("/tmp/readme_highlighted.html").as_uri(),
            wait_until="networkidle",
        )
        await page.pdf(
            path="README.pdf",
            format="A4",
            margin={"top": "18mm", "bottom": "18mm", "left": "15mm", "right": "15mm"},
            print_background=True,
        )
        await browser.close()
        print("Done: README.pdf")


if __name__ == "__main__":
    asyncio.run(md_to_pdf())
