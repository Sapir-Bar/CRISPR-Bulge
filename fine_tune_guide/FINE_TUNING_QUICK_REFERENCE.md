# Fine-Tuning Quick Reference Card

## 30-Second Quick Start

```bash
# Fine-tune on entire dataset
python fine_tune_1_fold.py --data_type GUIDE_SEQ --num_epochs 100

# Fine-tune with 5-fold cross-validation
python fine_tune_folds.py --data_type GUIDE_SEQ --k_fold_number 5

# Run examples
python main_fine_tune.py
```

## Python Quick Start

```python
from fine_tune_1_fold import fine_tune_handler
from OT_deep_score_src.general_utilities import Data_type

# Minimal (uses all defaults)
fine_tune_handler(data_type=Data_type.GUIDE_SEQ)

# With custom parameters
fine_tune_handler(
    data_type=Data_type.GUIDE_SEQ,
    num_epochs=100,
    learning_rate=0.00005,
    model_version="my_model"
)
```

## Common Parameters

| Use Case | Parameter | Value |
|----------|-----------|-------|
| **Small dataset** | k_fold_number | 5-10 |
| **Large dataset** | num_ensembles | 3-5 |
| **Conservative** | learning_rate | 0.00001 |
| **Aggressive** | learning_rate | 0.001 |
| **Quick test** | num_epochs | 30 |
| **Production** | num_epochs | 100+ |

## Dataset Shortcuts

```python
from OT_deep_score_src.general_utilities import Data_type

Data_type.CHANGE_SEQ           # CHANGEseq
Data_type.GUIDE_SEQ            # GUIDEseq
Data_type.FULL_GUIDE_SEQ       # Full GUIDEseq (expanded)
Data_type.NEW_GUIDE_SEQ        # NewGUIDEseq
Data_type.RHAMP_SEQ            # RHAMPseq
```

## Model Types

```python
from OT_deep_score_src.general_utilities import Model_type

Model_type.C_1                 # Small neural network
Model_type.C_2                 # Medium neural network
Model_type.C_3                 # Large neural network
Model_type.XGBOOST            # Gradient boosting
None                           # All models (default)
```

## Task Types

```python
from OT_deep_score_src.general_utilities import Model_task

Model_task.CLASSIFICATION_TASK  # Binary off-target presence
Model_task.REGRESSION_TASK      # Continuous cleavage efficiency
# Use both for complete prediction
(Model_task.CLASSIFICATION_TASK, Model_task.REGRESSION_TASK)
```

## One-Liners for Common Tasks

```python
from fine_tune_1_fold import fine_tune_handler
from fine_tune_folds import fine_tune_handler as fine_tune_cv
from OT_deep_score_src.general_utilities import Data_type, Model_task

# Quick test on new data
fine_tune_handler(data_type=Data_type.GUIDE_SEQ, num_epochs=30)

# Production 5-member ensemble
fine_tune_handler(data_type=Data_type.GUIDE_SEQ, num_ensembles=5, num_epochs=100)

# Cross-validation on small dataset
fine_tune_cv(data_type=Data_type.GUIDE_SEQ, k_fold_number=5)

# Fine-tune with lower learning rate (more conservative)
fine_tune_handler(learning_rate=0.00001, num_epochs=50)

# Exclude RHAMPseq from training
fine_tune_handler(data_types_to_exclude=[Data_type.RHAMP_SEQ])

# Fine-tune only regression models
fine_tune_handler(
    model_tasks=(Model_task.REGRESSION_TASK,),
    num_epochs=100
)
```

## CLI Command Templates

```bash
# Basic
python fine_tune_1_fold.py

# With dataset
python fine_tune_1_fold.py --data_type FULL_GUIDE_SEQ

# With custom hyperparameters
python fine_tune_1_fold.py \
  --data_type GUIDE_SEQ \
  --num_epochs 100 \
  --learning_rate 0.00005 \
  --model_version my_custom_v1

# Ensemble of 3 models
python fine_tune_1_fold.py \
  --data_type GUIDE_SEQ \
  --num_ensembles 3 \
  --num_epochs 150

# Cross-validation (5 folds)
python fine_tune_folds.py \
  --data_type GUIDE_SEQ \
  --k_fold_number 5 \
  --num_epochs 50

# List all options
python fine_tune_1_fold.py --help
python fine_tune_folds.py --help
```

## Key Directory Structure

```
files/bulges/1_folds/
├── {model_version}/
│   └── read_ts_0/
│       └── cleavage_models/
│           └── aligned/
│               └── {data_type}/
│                   ├── classification/
│                   │   └── c_2/ln_x_plus_one_trans/model_fold_0
│                   └── regression/
│                       └── c_2/ln_x_plus_one_trans/model_fold_0
```

## Recommended Settings by Use Case

### Scenario 1: Small Dataset (<200 samples)
```python
fine_tune_folds.fine_tune_handler(
    k_fold_number=5,
    num_epochs=50,
    learning_rate=0.0001,
    sample_weight=True
)
```

### Scenario 2: Large Dataset (>1000 samples)
```python
fine_tune_1_fold.fine_tune_handler(
    num_ensembles=5,
    num_epochs=100,
    learning_rate=0.00005
)
```

### Scenario 3: Very Different Domain
```python
fine_tune_1_fold.fine_tune_handler(
    learning_rate=0.001,
    num_epochs=150,
    num_ensembles=1
)
```

### Scenario 4: Similar Domain (Conservative)
```python
fine_tune_1_fold.fine_tune_handler(
    learning_rate=0.00001,
    num_epochs=50,
    num_ensembles=3
)
```

## Expected Runtime

| Configuration | GPU Time | CPU Time |
|---------------|----------|----------|
| 1 model, 50 epochs | 5-10 min | 30-60 min |
| 3 ensemble, 50 epochs | 15-30 min | 90-180 min |
| 10-fold CV, 50 epochs | 50-100 min | 5-10 hours |
| 5 ensemble, 150 epochs | 45-90 min | 4-8 hours |

## Troubleshooting Checklist

- [ ] Model version exists in `files/bulges/1_folds/`
- [ ] Dataset name is correct (use `Data_type.{NAME}`)
- [ ] Learning rate is reasonable (0.00001-0.001)
- [ ] Epochs is not too high (start with 50-100)
- [ ] GPU memory sufficient (check with `nvidia-smi`)
- [ ] Dataset is loaded correctly (check CSV format)

## Documentation Files

- **`FINE_TUNING_GUIDE.md`** - Comprehensive guide (400+ lines)
- **`FINE_TUNING_IMPLEMENTATION_SUMMARY.md`** - Technical summary
- **`main_fine_tune.py`** - Working examples with 100+ lines of inline docs
- **Docstrings** - Complete function documentation in source files

## Common Errors & Fixes

| Error | Fix |
|-------|-----|
| Model not found | Check `pretrained_model_version` name |
| Out of memory | Reduce ensemble count or dataset size |
| Slow training | Enable GPU or reduce model size |
| Poor results | Lower learning rate or increase epochs |

## Next Steps

1. Read [FINE_TUNING_GUIDE.md](FINE_TUNING_GUIDE.md) for detailed instructions
2. Run `python main_fine_tune.py` to see examples
3. Run `python fine_tune_1_fold.py --help` to see all options
4. Start with small experiment using template above
5. Iterate on hyperparameters based on results

---

**Version**: 1.0  
**Last Updated**: January 2026  
**Status**: Production Ready ✓
