# HTML-Toy

The toy application of HTML in gh-pages. No module, No backend, Just Toys.

## 结构

```text
index.html                                         目录首页
assets/base.css                                    统一 light theme 与页面布局
toys/physics/2026-12-22-string-vibration.html      Toy 01 · 一维弦振动
posts/physics/2026-12-22-string-vibration.md       Toy 01 本地写作笔记（Obsidian 格式，不接入 gh-pages）
```

## 统一约定

- 纯静态文件：无构建步骤、无 JS 模块、无后端、无外部 CDN 依赖；公式使用浏览器原生 MathML。
- Light theme：公共样式集中在 `assets/base.css`。
- 每个 toy 是独立页面，内容顺序固定为：**顶层标题 → toy 交互或动画 → 具体说明内容**。
- 目录与命名规则：`toys/<大类>/<YYYY-MM-DD>-<slug>.html` 与 `posts/<大类>/<YYYY-MM-DD>-<slug>.md` 成对维护，日期取创建日，大类目录按学科或主题划分（当前 `physics`）。新增大类时直接建目录，无需改动公共样式。
- `posts/` 存放同名 Obsidian 格式写作笔记（YAML frontmatter、callouts、行内 `$...$` 与多行 `$$...$$` 公式），供本地写作使用，站点页面不链接 `.md` 文件。

## 本地预览与发布

直接用浏览器打开 `index.html`；或在本目录启动任意静态服务器（例如 `python -m http.server 8000`），访问 `http://localhost:8000`。推送到 `gh-pages` 分支即可通过 GitHub Pages 访问。

## Toys

- **Toy 01 · 一维弦振动**：有限差分 leapfrog 模拟；可切换本征模、折线、高斯波包初值，调节波速 c、地基特征频率 ω₀、阻尼 γ 与 CFL；配套模态谱与色散关系图。说明部分覆盖微分方程、达朗贝尔通解、波数 k、固定端边界条件、相速度与群速度、数值色散，以及折线初值不呈光滑余弦的原因。
