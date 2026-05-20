# GAMES202 Homework

这是我的 GAMES202 高质量实时渲染课程作业仓库，包含课程框架中的 WebGL 实时渲染实验与 C++ 预计算 / 后处理实验。

## 实现内容

本仓库主要完成了以下内容：

- Blinn-Phong 基础着色与模型加载调试
- Shadow Map、PCF 与 PCSS 软阴影
- PRT 环境光照的球谐系数预计算与实时渲染
- 屏幕空间光线追踪与屏幕空间全局光照
- Kulla-Conty BRDF 的 LUT 预计算与实时多次散射补偿
- 实时光线追踪结果的单帧滤波、重投影与时域累积降噪

## 目录

```text
00/             基础 WebGL 框架与 Blinn-Phong
01/homework1/   Shadow Map / PCF / PCSS
02/prt/         PRT 离线预计算
02/homework2/   PRT 实时渲染
03/homework3/   Screen Space Global Illumination
04/lut-gen/     Kulla-Conty BRDF LUT 预计算
04/homework4/   Kulla-Conty BRDF 实时渲染
05/homework5/   Denoising
```

## 构建与运行

WebGL 部分需要在对应目录启动本地静态服务器后访问 `index.html`：

```text
cd 01/homework1
python -m http.server 8021
```

```text
cd 02/homework2
python -m http.server 8023
```

```text
cd 03/homework3
python -m http.server 8024
```

```text
cd 04/homework4
python -m http.server 8025
```

然后在浏览器中打开对应地址，例如：

```text
http://127.0.0.1:8021/index.html
```

C++ 预计算部分使用 CMake 构建。

PRT 预计算：

```text
cd 02/prt
cmake -S . -B build -DCMAKE_POLICY_VERSION_MINIMUM=3.5
cmake --build build --config Release
```

Kulla-Conty LUT 预计算：

```text
cd 04/lut-gen
cmake -S . -B build
cmake --build build --config Release
```

Denoising：

```text
cd 05/homework5
cmake -S . -B build
cmake --build build --config Release
```

运行降噪程序：

```text
cd 05
homework5/build/Release/Denoise.exe
```

## 说明

PRT 和 Kulla-Conty 的实时端会读取离线预计算得到的数据。Denoising 的输入数据位于 `05/examples`，输出结果会写入对应场景的 `output` 目录。
