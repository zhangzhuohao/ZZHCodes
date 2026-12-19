# GPS 行为视频裁剪与时间对齐

本流程以单次实验记录（session）为处理单位，将连续录像按试次（trial）裁剪，并建立视频帧与行为记录（Bpod）、电生理记录（Ephys）之间的时间对应关系。每个视频片段均配有同名 MAT 文件，记录试次编号、事件时间、逐帧时间及原始帧索引。

## 1. 行为事件与时间基准

在典型试次中，大鼠从起始口前往中央口，在中央口等待，随后离开并进入选择口。下表列出视频处理中使用的主要事件及其默认用途。

| 事件字段 | 行为定义 | 在视频处理中的作用 |
| --- | --- | --- |
| `InitInTime` | 进入起始口 | 确定分段时间映射的切换边界 |
| `InitOutTime` | 离开起始口 | Init 视角的裁剪中心 |
| `CentInTime` | 进入中央口 | 触发红外 LED 打标，作为各时间轴的对齐锚点及 Top、Field、Front 的裁剪中心 |
| `CentOutTime` | 离开中央口 | 提取检查帧，供人工核对离开中央口时的姿态 |

相机、Bpod 和电生理设备分别计时。同一事件在各系统中的时间戳通常不同。程序先确定视频中的 LED 信号与行为试次的对应关系，再以各试次的 CentIn 为锚点，分别计算每帧在 Bpod 和电生理时间轴上的位置。

**时间对齐与视频裁剪使用的事件可以不同。** 例如，Init 视角通过 Top 的 CentIn 信号完成时间对齐，随后以本试次的 InitOut 为中心裁剪。

## 2. 输入数据与运行环境

根据是否包含电生理记录选择入口脚本。脚本要求 session 根目录中仅有一个符合相应命名模式的 MAT 文件。

| 入口脚本 | 输入文件与变量 | 裁剪时间轴 |
| --- | --- | --- |
| [main_videoClipEphys.m](ToDir/main_videoClipEphys.m) | `RTarray*.mat` 中的 `r.BehaviorClass` 和 `r.Behavior`。行为与电生理事件已在生成 RTarray 时完成匹配 | Ephys，同时保留 Bpod 时间 |
| [main_videoClipBeh.m](ToDir/main_videoClipBeh.m) | `GPSBehSessionClass*.mat` 中的行为对象 `obj` | Bpod |

将入口脚本复制到 session 根目录，并将该目录设为 MATLAB 当前工作目录。运行前确认 `ZZHCodes` 中的相关函数与行为类已加入 MATLAB 搜索路径。入口脚本通过 `pwd` 定位输入文件，启动时执行 `clear`，会清空当前工作区。

以下以 Lamine 20251116 为例，列出电生理版的运行目录结构。实际运行时，仅需提供待处理视角及其参考视角的录像与时间戳文件。

```text
Lamine/20251116/
├── main_videoClipEphys.m
├── RTarray_Lamine_20251116.mat
├── Top/       Cam*.avi 和 Cam*.txt
├── Field/     Cam*.avi 和 Cam*.txt
├── Front/     Cam*.avi 和 Cam*.txt
└── Init/      Cam*.avi 和 Cam*.txt
```

## 3. 参数配置

在入口脚本的前两节设置录像参数和裁剪窗口，随后按节执行。首次处理某种录像配置时，建议先在 Top 视角抽查试次匹配和事件画面，再扩展至其他视角。

**默认输出目录为当前工作目录，程序会重新生成同名视频。** 如需保留既有结果，或分别运行行为版与电生理版，应为各次处理指定独立的 `settings.output` 目录。

### 3.1 打标方式与视角选择

#### 常规配置（Lamine 20251116）

后续实验沿用 Lamine 的打标设置。Top 和 Field 均记录 BitCode 信号，各自独立解码并完成时间对齐。Front 和 Init 使用 Top 作为时间参考。下例导出全部四个视角。入口脚本默认仅导出 Top，首次核对时可保留该默认值。

```matlab
% Lamine 20251116: independent BitCode markers on Top and Field
settings.output = fullfile(pwd,'ClipTestEphys');
settings.bit_code = true;
settings.field_led = true;
exportViews = [true true true true];  % Top, Field, Front, Init
```

处理全部四个视角时，命令窗口在 `[2/4]` 列出需要手动圈选 LED 感兴趣区域（ROI）的视角。依次为 Top 和 Field 圈选 ROI 并提取亮度。进入 `[3/4]` 后，分别为两个视角选择亮度阈值和持续时间–亮度判别边界。Front 和 Init 无需手动选择。

#### 早期配置（Michael 20240716a）

Michael 的 Top 以约 200 ms 的持续亮灯标记 CentIn，Field 未记录独立 LED 信号。沿用上例的输出目录设置和视角选择，仅需调整以下两项。

```matlab
% Michael 20240716a: single pulses on Top only
settings.bit_code = false;
settings.field_led = false;
```

此时仅需在 Top 视角圈选 ROI 和筛选亮灯区间。单脉冲不含 Trial ID，需额外选择事件序列匹配的得分阈值（见 5.1 节）。Field、Front 和 Init 均以 Top 为参考。

#### 参数说明

| 参数 | 设置依据 |
| --- | --- |
| `settings.bit_code` | 持续约 200 ms 的单脉冲设为 `false`，包含试次编号的 BitCode 设为 `true` |
| `settings.field_led` | Field 有独立打标信号时设为 `true`，否则设为 `false` 并以 Top 为参考。Front 和 Init 始终以 Top 为参考 |
| `exportViews` | 按 Top、Field、Front、Init 的顺序指定导出视角。仅导出 Front 时设为 `[false false true false]`，程序仍会处理 Top 以获得参考时间 |
| `settings.bit.fs` | BitCode 解码所用相机的采样率，默认 50 Hz。参考视角与待对齐视角的帧率可以不同 |

在 Michael 20240716a 中，Top 和 Front 的帧率为 50 Hz，Field 和 Init 为 20 Hz。程序保留各相机的原始采样时间，无需统一帧率。

### 3.2 裁剪窗口

`VideoEvent` 指定裁剪中心，`Pre` 和 `Post` 分别指定事件前、后的保留时长，单位为 ms。

| 视角 | 主要观察内容 | `VideoEvent` | `Pre`（ms） | `Post`（ms） |
| --- | --- | --- | ---: | ---: |
| Top | 中央口及选择口附近的俯视动作 | CentInTime | 1000 | 3000 |
| Field | 从起始区到中央口的移动过程 | CentInTime | 10000 | 500 |
| Front | 中央口附近的正面动作 | CentInTime | 1000 | 3000 |
| Init | 离开起始口的动作 | InitOutTime | 2000 | 2000 |

例如，`settings.Top.Post = 5000` 将 Top 视角的窗口末端设为 CentIn 后 5 s。Front 的初始参数复制自 Top，单独调整 Front 时应在 `settings.Front = settings.Top` 之后赋值。各视角的 `XRev` 控制画面是否水平翻转。

## 4. 帧索引与 LED 信号提取

### 4.1 原始时间戳与 AVI 帧的逐段配对

[ExtractVideoFrameInfo](Func/ExtractVideoFrameInfo.m) 按各 TXT 文件的首个时间戳确定录像段顺序。每个 TXT 依次包含毫秒时间戳、从 0 开始的相机帧编号（Frame ID）和一行汇总信息（如 `90000/45000`）。首个 0 计入帧编号序列，末尾汇总行不参与计数。

相机帧编号用于检查记录的连续性。读取 AVI 时，程序使用从 1 开始的 MATLAB 文件内帧索引。若同一录像段因文件大小限制拆分为多个 AVI，程序先汇总同名主文件和带下划线后缀的续写文件的帧数，再与该段 TXT 配对。

| 检查结果 | 处理方式 |
| --- | --- |
| 时间戳数与 AVI 总帧数一致 | 按记录顺序逐帧配对 |
| 时间戳数比 AVI 总帧数多 1 | 发出警告，舍弃该段最后一个时间戳。下一段从其首个时间戳开始配对 |
| 相机帧编号跳号 | 发出警告，保留记录的时间戳，不插入视频帧 |
| 其他数量差异、AVI 未配对或时间戳未严格递增 | 报错并停止处理 |

舍弃末尾时间戳的处理基于**多余时间戳位于段末**这一假设。仅凭数量差异无法确定缺帧位置。涉及录像段边界的分析应结合原始画面复核。

配对后的原始相机时间戳保存在局部变量 `times_raw` 中。`frameInfo.tsStart` 为该视角的首帧时间戳，`frameInfo.tframe = times_raw - frameInfo.tsStart` 为各帧相对于首帧的时间，单位均为 ms。

### 4.2 LED 感兴趣区域的选取

对具有独立打标信号的视角，程序默认读取首个 AVI 的第 1000–3000 帧，生成最大强度投影图。在投影图上沿 LED 边缘手动勾画感兴趣区域（ROI），避开反光区域和其他常亮光源。若所选帧段未覆盖打标事件，可调整 `settings.maskRange`，单位为帧。

程序计算每帧 ROI 内的像素强度总和，并将结果保存至 `RawFrameInfoTop.mat` 或 `RawFrameInfoField.mat`。无独立打标信号的视角跳过 ROI 提取。

### 4.3 LED 亮灯区间的识别

[FindLEDonoffGPS](Func/FindLEDonoffGPS.m) 对亮度序列去趋势并减去中位数，随后进行两次人工筛选。每次选择均以鼠标右键结束。

1. **亮度阈值。** 在直方图上选择区分背景与亮灯信号的阈值。连续超过阈值的帧构成候选亮灯区间。
2. **持续时间与亮度联合筛选。** 在以持续时间的对数为横轴、区间亮度中位数为纵轴的散点图上选取多个点，拟合线性判别边界。程序剔除低于边界的候选区间。对于 BitCode 录像，应重点检查编码中的短脉冲是否得到保留。

## 5. 试次匹配与时间映射

### 5.1 试次编号的确定

[MatchVideoTrials](Func/MatchVideoTrials.m) 根据打标方式确定视频事件对应的实际试次编号（Trial ID）。

- **BitCode 打标。** 默认信号头由 120 ms 亮灯和 60 ms 熄灯组成，随后为 9 位试次编码，每位持续 60 ms。程序解码得到 Trial ID，并将信号头的起始时间作为视频中的 CentIn 时间。通过 `BitDecoding_Top.png` 检查编号顺序及异常跳变。
- **单脉冲打标。** [findseqmatchrev](Func/findseqmatchrev.m) 根据 LED 起始时间序列与 CentIn 事件序列的相对时间关系计算匹配得分。根据得分分布手动设定最低可信阈值。电生理版依次匹配 Bpod 和 Ephys 事件，分别设置阈值，仅保留两次匹配指向同一 Trial ID 的事件。

程序按实际 Trial ID 检索事件，要求至少两个有效且编号严格递增的匹配试次。删除试次或记录起点不同均可能导致 Trial ID 与表格行号不一致。例如，Michael 20240716a 的行为记录包含试次 1–89，电生理记录从试次 2 开始，最终匹配到试次 2–89，共 88 个。

### 5.2 独立打标视角的分段映射

[AlignVideoFrameTime](Func/AlignVideoFrameTime.m) 调用 [MapVidFrameTime2Bpod](Func/MapVidFrameTime2Bpod.m)，分别将视频帧时间映射至 Bpod 时间轴和可用的 Ephys 时间轴。以下各项均以 ms 表示。

```text
帧的目标时间 = 帧的视频时间 − 本试次 LED 起始时间 + 本试次 CentIn 在目标时间轴上的时间
```

每个时间段内使用固定偏移量，保留原始帧间隔。默认根据本试次 CentIn 与 InitIn 的时间差估计视频中的 InitIn 时刻，从该时刻前 500 ms 起使用本试次的偏移量。首个和末个有效锚点的偏移量分别延伸至录像起点和终点。

### 5.3 以 Top 为参考的跨视角映射

各相机的原始时间戳需具有共同的时间基准。程序根据两台相机的首帧时间差，将待对齐视角的帧时间转换至 Top 的录像时间坐标。对每一帧，程序查找时间最近的 Top 帧，在该帧的目标时间上加回两帧的原始时间差。

Front 和无独立打标信号的 Field 直接使用 Top 的映射结果。Init 沿用早期程序的零时差设置（`lagMs = 0`），即在 CentIn 前 500 ms 切换偏移量。录像中断或 Top 参考画面覆盖不足的区间应单独复核。

## 6. 视频导出与质量检查

### 6.1 输出文件

下表路径均相对于 `settings.output`。以 Top 为例，其他视角采用相同的目录结构。

| 文件 | 内容与用途 |
| --- | --- |
| `ROI_Mask_*.png`、`LED_On_*.png` | ROI 位置与亮灯区间筛选结果 |
| `BitDecoding_*.png` 或 `AlignmentBpod_*.png`、`AlignmentEphys_*.png` | BitCode 解码结果或事件序列匹配诊断图 |
| `FrameInfoTop.mat`、`FrameInfoTop.csv` | 逐帧时间、原始文件名及帧索引。CSV 中的时间单位为 ms |
| `UsedData.mat` | 各视角的帧信息、帧表及本次配置，供后续重新裁剪 |
| `Top/Clips/*.mp4` 及同名 `.mat` | 试次视频及其元数据 `VidMeta` |
| `Top/Clips/FrameCheck/*.png` | 最接近 `CheckingEvent` 的原始画面，默认事件为 CentOut |

### 6.2 裁剪条件与检查帧判读

[ExportVideoClips](Func/ExportVideoClips.m) 按目标时间轴上的事件窗口选帧。若窗口跨越多个 AVI、可用帧少于两帧，或任一端的实际覆盖时长比设定值短超过 50 ms，程序跳过该试次。因此，各视角导出的视频数量可能少于匹配试次数。

`settings.visible = 'on'`（默认）在导出时显示当前视角的裁剪画面。设为 `'off'` 可隐藏画面，ROI 选择窗口、LED 筛选窗口和导出进度条仍正常显示。关闭预览窗口仅隐藏当前片段的画面。关闭进度条将中断当前片段及后续视角的导出，并保留已完成的片段。

默认播放速度为实际速度的 0.4 倍（`settings.play_speed = 0.4`），覆盖 4 s 行为过程的片段播放时长约为 10 s。定量分析应使用元数据中的逐帧时间。

[ExportVideoCheckFrame](Func/ExportVideoCheckFrame.m) 在本视角的完整帧序列中查找最接近检查事件的帧，搜索范围包括裁剪窗口之外的画面。若事件缺失，或最近帧与事件的时间差超过该视角帧间隔的中位数，程序发出警告，并将检查帧索引和时间记为 `NaN`。

检查帧与事件的时间差反映采样时间的接近程度，无法单独验证跨系统同步精度。建议抽查多个试次的 Top 和 Front 画面，核对动物离开中央口的动作，重点检查录像段切换前后的试次。Init 视角朝向起始口，CentOut 时动物可能已离开该视野。

### 6.3 元数据与原始帧追溯

| `VidMeta` 字段 | 定义 |
| --- | --- |
| `EventIndex` | 实际 Trial ID |
| `EventFrame` | 最接近裁剪事件的帧在片段内的序号 |
| `FrameIndx` | 片段各帧在该视角完整录像序列中的索引 |
| `EventTimeB`、`EventTimeE` | 事件在 Bpod、Ephys 时间轴上的时间，单位为 s |
| `FrameTimesB`、`FrameTimesE` | 片段各帧在对应时间轴上的时间，单位为 ms |
| `FrameCheck.Event` | 检查事件名称，仅在 `settings.frame_check = true` 时生成 `FrameCheck` 子结构体 |
| `FrameCheck.EventTime`、`FrameCheck.FrameTime` | 检查事件和最近帧在裁剪时间轴上的时间，单位均为 ms |
| `FrameCheck.FrameIndx` | 检查帧在该视角完整录像序列中的索引 |
| `FrameCheck.FrameTime - FrameCheck.EventTime` | 检查帧相对事件的时间差，单位为 ms。正值表示采样时刻晚于事件 |

纯行为版不包含电生理字段。`FrameInfo` 沿用原有的时间单位约定，其中 `tEventBpod` 和 `tLEDonBpod` 的单位为 s，`tEventEphys`、`tLEDonEphys` 及两套逐帧时间的单位均为 ms。

以 `Lamine_20251116_CentIn470995_TopView.mp4` 为例，文件名中的 470995 表示取整后的电生理事件时间（ms），对应的实际试次编号为 41。该片段共 201 帧，其中第 51 帧最接近 CentIn，对应 Top 完整录像序列中的第 23453 帧。完成裁剪后，可通过以下代码定位并读取原始 AVI 中的对应画面。

```matlab
clipFile = 'Lamine_20251116_CentIn470995_TopView.mat';
load(fullfile(settings.output,'Top','Clips',clipFile),'VidMeta');
load(fullfile(settings.output,'FrameInfoTop.mat'),'FrameInfoTop');

sessionFrame = VidMeta.FrameIndx(VidMeta.EventFrame);
aviName = FrameInfoTop.MyVidFiles{sessionFrame};
aviFrame = FrameInfoTop.AviFrameIndx(sessionFrame);
reader = VideoReader(fullfile(settings.root,'Top',aviName));
imshow(read(reader,aviFrame));
```

## 7. 中间结果复用与重新处理

### 7.1 调整 LED 筛选阈值

若工作区仍保留 `data`，直接重新执行试次匹配、时间映射和导出部分。若 MATLAB 已重启，先运行参数配置与数据加载部分。仅处理 Top 时，可按以下方式恢复 ROI 亮度序列，再从试次匹配部分继续运行。

```matlab
data = load(fullfile(settings.output,'RawFrameInfoTop.mat'));
processViews = [true false false false];
exportViews = processViews;
```

若调整了 ROI 的位置或范围，需重新提取逐帧亮度。

### 7.2 调整裁剪窗口或播放速度

确认 session、入口脚本和时间映射配置与原处理一致。运行参数配置与数据加载部分后，执行 `data = load(fullfile(settings.output,'UsedData.mat'))`，随后直接运行导出部分。`exportViews` 仅可选择已完成时间映射的视角。

### 7.3 保留既有结果

`settings.remake = false` 时，程序跳过已有的 MP4 与同名 MAT 文件，也不会补导对应的检查帧。该参数不控制帧表和 `UsedData.mat` 的覆盖行为。如需保留完整的既有结果，应另设输出目录。
