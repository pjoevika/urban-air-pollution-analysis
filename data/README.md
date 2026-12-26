# Local data setup (private)

The repository does not distribute personal monitoring data, course-supplied data, exact field-event times, or row-level predictions. Restore only inputs you own or are authorized to use. All paths under this directory except this README are ignored by Git, as are regenerated outputs and figures.

From a private copy of the original project, restore:

| Local path | Description |
|---|---|
| `data/personal/` | The 20 original AirCasting CSV exports only (including any double .csv extension), no extra files |
| `data/personal_annotations_v2.csv` | Original field annotation file |
| `data/private_expected_sessions.csv` | Private session manifest with columns `session_id,session_name`; copy the original session-name checks from script 01 in the private original project. A full mapping is preferable. |
| `data/private_case_windows.csv` | Optional private windows with columns `session_id,case,start_time,end_time`; recover the original four cases from script 02, using local date-time strings |
| `data/campus/train.csv` | Original authorized campus training dataset |
| `data/campus/test.csv` | Original authorized campus testing dataset |
| `data/reference_station/` | Original OpenAQ gzip CSV cache (scripts 04 and 06 can also attempt authorized retrieval from the archive) |
| `data/processed/` | Generated automatically during the workflow |

The original script 01 expects 20 exports and checks chronological session ID assignment to protect annotation joins. Restore the private manifest before running it. Script 02 creates descriptive outputs even without the optional case-window file, but skips the precise event plots.

Do not commit private files even if you later change the repository visibility. Git may retain files in commit history if they were previously tracked; check staged files before committing. If your instructor or dataset owner prohibits sharing project code or derived statistics, keep the repository private or remove those materials until permission is granted.
