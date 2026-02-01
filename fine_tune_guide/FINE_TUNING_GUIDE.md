# Fine-Tuning Guide for CRISPR-Bulge Models

This guide explains how to fine-tune existing CRISPR-Bulge models on new datasets or for new tasks.

## Overview

Fine-tuning allows you to adapt pre-trained models to your specific needs by continuing training on a new dataset. This approach:
- **Preserves learned features** from the original training data
- **Requires less data** than training from scratch
- **Reduces training time** significantly
- **Achieves better performance** on small datasets compared to training from scratch

## Quick Start

### 1. Fine-tune on Entire Dataset (No Cross-Validation)

```python
from fine_tune_1_fold import fine_tune_handler
from OT_deep_score_src.general_utilities import Data_type, Model_task

fine_tune_handler(
    data_type=Data_type.GUIDE_SEQ,
    model_version="my_custom_model_v1",
    pretrained_model_version="5_revision",
    num_epochs=100,
    learning_rate=0.00005
)
```

Or from command line:

```bash
python fine_tune_1_fold.py \
    --data_type GUIDE_SEQ \
    --model_version my_custom_model_v1 \
    --pretrained_model_version 5_revision \
    --num_epochs 100 \
    --learning_rate 0.00005
```

### 2. Fine-tune with Cross-Validation

```python
from fine_tune_folds import fine_tune_handler
from OT_deep_score_src.general_utilities import Data_type, Model_task

fine_tune_handler(
    data_type=Data_type.GUIDE_SEQ,
    model_version="my_custom_model_cv",
    pretrained_model_version="5_revision",
    k_fold_number=5,
    num_epochs=50,
    learning_rate=0.0001
)
```

Or from command line:

```bash
python fine_tune_folds.py \
    --data_type GUIDE_SEQ \
    --model_version my_custom_model_cv \
    --pretrained_model_version 5_revision \
    --k_fold_number 5 \
    --num_epochs 50
```

### 3. Run Example Fine-Tuning Scenarios

```bash
python main_fine_tune.py
```

This runs several example fine-tuning scenarios demonstrating different configurations.

## File Structure

### New Fine-Tuning Modules

- **`fine_tune_1_fold.py`**: Fine-tune models on entire dataset
  - `fine_tune_handler()`: Main handler function
  - `fine_tune_on_one_dataset()`: Generate fine-tuning specifications
  - `validate_args_params()`: Validate and prepare parameters
  - Command-line interface for direct execution

- **`fine_tune_folds.py`**: Fine-tune models with k-fold cross-validation
  - `fine_tune_handler()`: Main handler for cross-validation fine-tuning
  - `fine_tune_on_guide_seq_or_change_seq_specs()`: Generate cross-validation specs
  - `validate_args_params()`: Validate parameters
  - Command-line interface

- **`main_fine_tune.py`**: Example entry point
  - Demonstrates various fine-tuning scenarios
  - Shows best practices and parameter recommendations
  - Comprehensive usage guide and tips

### Updated Modules

- **`OT_deep_score_src/train_utilities.py`**: Added fine-tuning functions
  - `k_fold_fine_tune()`: K-fold cross-validation fine-tuning
  - `fine_tune()`: Single fine-tuning function
  - Loads pre-trained models and continues training

- **`train_and_predict_scripts/utilities.py`**: Added fine-tuning orchestration
  - `fine_tune_main()`: Manages fine-tuning for multiple model specifications
  - Integrates with data loading and model management pipeline

## Parameters Explained

### Data Configuration

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `data_type` | Data_type | GUIDE_SEQ | Dataset to fine-tune on |
| `data_types_to_exclude` | list | None | Dataset types to exclude from fine-tuning |
| `read_threshold` | int | 0 | Threshold for filtering off-targets by read count |

### Model Configuration

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `model_version` | str | "5_revision_custom" | Identifier for the fine-tuned model |
| `pretrained_model_version` | str | "5_revision" | Version of model to fine-tune from |
| `model_type` | Model_type | None | Specific model type (C_1, C_2, C_3, XGBOOST, or None for all) |

### Fine-Tuning Configuration

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `num_epochs` | int | 50 | Number of training epochs |
| `learning_rate` | float | 0.0001 | Learning rate for optimizer |
| `sample_weight` | bool | False | Use sample weights during training |
| `num_ensembles` | int | 1 | Number of ensemble members to train |

### Cross-Validation Configuration

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `k_fold_number` | int | 10 | Number of cross-validation folds |
| `load_predefined_folds` | bool | False | Load pre-defined fold splits |

### Task Configuration

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `model_tasks` | tuple | Both | Tasks: CLASSIFICATION_TASK, REGRESSION_TASK, or both |

## Available Datasets

Use these values for `data_type` parameter:

- `Data_type.CHANGE_SEQ`: CHANGEseq dataset
- `Data_type.GUIDE_SEQ`: GUIDEseq dataset
- `Data_type.FULL_GUIDE_SEQ`: Full GUIDEseq dataset (expanded)
- `Data_type.NEW_GUIDE_SEQ`: NewGUIDEseq dataset
- `Data_type.RHAMP_SEQ`: RHAMPseq dataset
- And others as defined in `OT_deep_score_src/general_utilities.py`

## Advanced Examples

### Example 1: Fine-tune Ensemble on Expanded Dataset

```python
from fine_tune_1_fold import fine_tune_handler
from OT_deep_score_src.general_utilities import Data_type, Model_task

# Fine-tune 5 ensemble members for production use
fine_tune_handler(
    data_type=Data_type.FULL_GUIDE_SEQ,
    model_version="production_v1",
    pretrained_model_version="5_revision",
    num_ensembles=5,
    model_tasks=(Model_task.CLASSIFICATION_TASK, Model_task.REGRESSION_TASK),
    num_epochs=150,
    learning_rate=0.00003,
    sample_weight=True
)
```

### Example 2: Fine-tune with Cross-Validation and Custom Parameters

```python
from fine_tune_folds import fine_tune_handler
from OT_deep_score_src.general_utilities import Data_type, Model_task

# Fine-tune with 5-fold cross-validation on custom dataset
fine_tune_handler(
    data_type=Data_type.GUIDE_SEQ,
    model_version="cv_optimized",
    pretrained_model_version="5_revision",
    k_fold_number=5,
    num_epochs=75,
    learning_rate=0.00005,
    sample_weight=True
)
```

### Example 3: Excluding Specific Datasets

```python
from fine_tune_1_fold import fine_tune_handler
from OT_deep_score_src.general_utilities import Data_type, Model_task

# Fine-tune while excluding RHAMPseq sgRNAs
fine_tune_handler(
    data_type=Data_type.FULL_GUIDE_SEQ,
    data_types_to_exclude=[Data_type.RHAMP_SEQ],
    model_version="custom_no_rhamp",
    pretrained_model_version="5_revision",
    num_epochs=100
)
```

## Fine-Tuning Tips & Best Practices

### 1. Learning Rate Selection

- **Default (0.0001)**: Good starting point for most datasets
- **Smaller (0.00001-0.00003)**: Use when dataset is very similar to pre-training data
- **Larger (0.001-0.01)**: Use when dataset is very different from pre-training data
- **Rule of thumb**: Use learning rates 10-100x smaller than training from scratch

```python
# Conservative fine-tuning (preserve pre-trained weights)
fine_tune_handler(learning_rate=0.00001, num_epochs=50)

# Aggressive fine-tuning (adapt more to new data)
fine_tune_handler(learning_rate=0.001, num_epochs=150)
```

### 2. Epoch Selection

- **Small datasets (< 200 samples)**: 30-50 epochs
- **Medium datasets (200-1000 samples)**: 50-100 epochs
- **Large datasets (> 1000 samples)**: 100-200 epochs
- **Monitor**: Watch validation metrics to avoid overfitting

```python
# Quick fine-tuning on small dataset
fine_tune_handler(num_epochs=30)

# Thorough fine-tuning on larger dataset
fine_tune_handler(num_epochs=100)
```

### 3. Cross-Validation vs. Single Fold

- **Cross-validation**: Use for datasets with < 500 samples for more reliable evaluation
- **Single fold**: Use for larger datasets (faster, still effective)
- **Ensemble**: Always use 3-5 ensemble members for production systems

```python
# Small dataset - use cross-validation
from fine_tune_folds import fine_tune_handler
fine_tune_handler(k_fold_number=5)

# Large dataset - can use single fold
from fine_tune_1_fold import fine_tune_handler
fine_tune_handler(num_ensembles=5)
```

### 4. Sample Weights

Use when your dataset has imbalanced positive/negative examples:

```python
# Enable sample weighting for imbalanced data
fine_tune_handler(sample_weight=True)
```

### 5. Ensemble Models

Train multiple ensemble members for improved robustness:

```python
# Single model (quick, less robust)
fine_tune_handler(num_ensembles=1)

# Production setup (slower, more robust)
fine_tune_handler(num_ensembles=5)
```

### 6. Model Selection

Fine-tune specific model types or all:

```python
from OT_deep_score_src.general_utilities import Model_type

# Fine-tune all models (C_1, C_2, C_3, XGBOOST)
fine_tune_handler(model_type=None)

# Fine-tune only neural network models
fine_tune_handler(model_type=Model_type.C_2)
```

## Monitoring Fine-Tuning Progress

The fine-tuning process will print progress information:

```
================================================================================
Fine-tuning ensemble member 1/1
================================================================================

Fine-tune fold 0
sgRNAs left for test for this fold: [...]
************** features build time: XX.XX **************
Successfully loaded pre-trained model from: ...
Fine-tuning ModelType.C_2 for ModelTask.CLASSIFICATION_TASK
...
Fine-tuned model saved to: files/bulges/1_folds/model_version/...
```

## Output Structure

Fine-tuned models are saved to:

```
files/bulges/1_folds/
├── {model_version}/
│   └── read_ts_{threshold}/
│       └── cleavage_models/
│           ├── aligned/
│           │   ├── {data_type}/
│           │   │   ├── classification/
│           │   │   │   └── c_2/
│           │   │   │       └── ln_x_plus_one_trans/
│           │   │   │           └── model_fold_0
│           │   │   └── regression/
│           │   └── non_aligned/
│           └── ...
```

## Making Predictions with Fine-Tuned Models

After fine-tuning, use predictions as follows:

```python
from train_and_predict_scripts.utilities import ensemble_predict

# Generate predictions using fine-tuned ensemble
predictions = ensemble_predict(
    ensemble_components_file_path_and_name_list=[
        "files/bulges/1_folds/my_custom_model_v1_{}/read_ts_0/cleavage_models/aligned/"
        "GUIDE_SEQ/classification/c_2/ln_x_plus_one_trans/model_fold_0".format(i) 
        for i in range(5)
    ],
    dataset_df="your_test_data.csv"
)
```

## Troubleshooting

### Issue: "Could not load pre-trained model"

**Solution**: Ensure `pretrained_model_version` matches an existing model directory:
```bash
ls files/bulges/1_folds/  # Check available model versions
```

### Issue: Out of Memory (OOM) during fine-tuning

**Solutions**:
- Reduce `val_size` in fit_parameters
- Reduce number of samples in dataset
- Use smaller model type (C_1 instead of C_3)
- Fine-tune fewer ensemble members

### Issue: Poor fine-tuning performance

**Solutions**:
- Increase `num_epochs` (current value may be too low)
- Decrease `learning_rate` (current value may be too high)
- Ensure dataset is correctly formatted
- Check that dataset is actually different from pre-training data
- Use cross-validation to get more reliable estimates

## Citation

If you use the fine-tuning functionality, please cite the original CRISPR-Bulge paper and acknowledge the fine-tuning extension.

## Support

For issues or questions about fine-tuning:
1. Check the examples in `main_fine_tune.py`
2. Review the docstrings in the respective fine_tune_*.py files
3. Examine the training utilities in `OT_deep_score_src/train_utilities.py`
