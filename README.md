# PortableCalibration_spectrum V2

[Windows x64 程序包](./PortableCalibration_v2_Windows_lite.zip) · [源码](./PortableCalibration_v2_source.zip) · [验证数据](./PortableCalibration_v2_validation.zip) · [SHA-256](./SHA256.txt)

本分支仅提供下载。对应的源码提交为 [008f99f](https://github.com/m411820025-del/geant4-fast/commit/008f99fc95766863288e0884aa772f2f3fca5d66)，请参阅[使用说明](https://github.com/m411820025-del/geant4-fast/blob/008f99fc95766863288e0884aa772f2f3fca5d66/PortableCalibration_spectrum/README.md)。

Windows 精简包已包含编译好的程序。解压后在含 Run.cmd 的目录打开 PowerShell。首次使用请先安装配套物理数据。如果已有匹配的 Geant4 11.5.0 数据，请设置 GEANT4_DATA_DIR 并跳过第一条命令。

```powershell
.\windows\Install-Data.ps1
.\Run.cmd --check --threads 2 --model examples\wall120.txt
.\Run.cmd --model examples\wall120.txt --threads 4 --events 100000 --batches 6 --roi 50 700 --out results120
```

示例计数和分辨率仅供验证。实测活度反算前需核对产额、能区、仪器标定和统计误差。G4EMLOW 数据仅限在 Geant4 中使用，禁止商业用途。

This product includes software developed by Members of the Geant4 Collaboration (http://cern.ch/geant4).
