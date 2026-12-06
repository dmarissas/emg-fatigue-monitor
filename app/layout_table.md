Window: `UIFigure`, Position [80 60 1180 760], Resize off, Name "EMG Fatigue Monitor"

| # | Component | Name (Component Browser) | Position [left bottom width height] | Inspector settings |
|---|---|---|---|---|
| 1 | Label | `SubjectDropDownLabel` | [15 714 50 22] | Text "Subject", HorizontalAlignment right |
| 2 | Drop Down | `SubjectDropDown` | [70 712 60 26] | Items {1, 2, ..., 13}, Value "1" |
| 3 | Label | `TrialDropDownLabel` | [145 714 35 22] | Text "Trial", HorizontalAlignment right |
| 4 | Drop Down | `TrialDropDown` | [185 712 60 26] | Items {1, 2, ..., 12}, Value "1" |
| 5 | Label | `ModelDropDownLabel` | [260 714 45 22] | Text "Model", HorizontalAlignment right |
| 6 | Drop Down | `ModelDropDown` | [310 712 150 26] | Items {held-out (honest), full (all subjects)}, Value "held-out (honest)" |
| 7 | Button | `LoadButton` | [480 710 80 30] | Text "Load", ButtonPushedFcn callback |
| 8 | Button | `PlayButton` | [570 710 80 30] | Text "Play", ButtonPushedFcn callback |
| 9 | Button | `PauseButton` | [660 710 80 30] | Text "Pause", ButtonPushedFcn callback |
| 10 | Label | `SpeedDropDownLabel` | [760 714 45 22] | Text "Speed", HorizontalAlignment right |
| 11 | Drop Down | `SpeedDropDown` | [810 712 65 26] | Items {x1, x5, x20, x60}, Value "x20" |
| 12 | Label | `StatusLamp` | [15 668 1150 34] | Text "no recording loaded", FontSize 15, bold, BackgroundColor [0.9 0.9 0.9] |
| 13 | Label | `InfoLabel` | [15 642 1150 22] | Text empty, FontAngle italic |
| 14 | Axes | `EMGAxes` | [15 455 1150 180] | Title "Target muscle EMG (filtered) and envelope" |
| 15 | Axes | `TrendAxes` | [15 235 1150 210] | Title "Personal fatigue trend (% of the first 20 s, 15 s mean)" |
| 16 | Axes | `ProbAxes` | [15 15 1150 210] | Title "Exhaustion warning score, EMG only (trained on \"ends within 60 s\")" |
