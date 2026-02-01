"""
This module provides examples and entry point for fine-tuning existing CRISPR-Bulge models
on new datasets or tasks. It demonstrates both single-fold and cross-validation fine-tuning.
"""
import tensorflow as tf

import fine_tune_1_fold
import fine_tune_folds
from OT_deep_score_src.general_utilities import Data_type, Model_task


def main():
    """
    Main entry point showing various fine-tuning examples.

    This function demonstrates:
    1. Fine-tuning on entire dataset (single-fold)
    2. Fine-tuning with cross-validation
    3. Fine-tuning with ensemble models
    """
    # Enable GPU memory growth
    gpus = tf.config.experimental.list_physical_devices('GPU')
    if gpus:
        try:
            for gpu in gpus:
                tf.config.experimental.set_memory_growth(gpu, True)
            logical_gpus = tf.config.experimental.list_logical_devices('GPU')
            print(len(gpus), "Physical GPUs,", len(logical_gpus), "Logical GPUs")
        except RuntimeError as e:
            print(e)

    print("\n" + "="*80)
    print("EXAMPLE 1: Fine-tune models on entire FULL_GUIDE_SEQ dataset")
    print("="*80)
    # Fine-tune pre-trained models from CHANGE-seq on Full GUIDE-seq dataset
    # This trains on the entire dataset without cross-validation
    fine_tune_1_fold.fine_tune_handler(
        read_threshold=0,
        sample_weight=False,
        data_type=Data_type.FULL_GUIDE_SEQ,
        data_types_to_exclude=None,
        model_version="5_revision_custom",
        pretrained_model_version="5_revision",
        num_ensembles=1,
        model_tasks=(Model_task.CLASSIFICATION_TASK, Model_task.REGRESSION_TASK),
        model_type=None,
        num_epochs=100,
        learning_rate=0.00005)

    print("\n" + "="*80)
    print("EXAMPLE 2: Fine-tune with 5-fold cross-validation on GUIDE_SEQ dataset")
    print("="*80)
    # Fine-tune models using 5-fold cross-validation for better performance evaluation
    fine_tune_folds.fine_tune_handler(
        read_threshold=0,
        sample_weight=False,
        data_type=Data_type.GUIDE_SEQ,
        model_version="5_revision_cv_custom",
        pretrained_model_version="5_revision",
        num_ensembles=1,
        model_tasks=(Model_task.CLASSIFICATION_TASK, Model_task.REGRESSION_TASK),
        k_fold_number=5,
        num_epochs=50,
        learning_rate=0.0001)

    print("\n" + "="*80)
    print("EXAMPLE 3: Fine-tune ensemble of 3 models on custom dataset")
    print("="*80)
    # Fine-tune multiple ensemble members for more robust predictions
    fine_tune_1_fold.fine_tune_handler(
        read_threshold=0,
        sample_weight=True,
        data_type=Data_type.GUIDE_SEQ,
        data_types_to_exclude=None,
        model_version="5_revision_ensemble_custom",
        pretrained_model_version="5_revision",
        num_ensembles=3,
        model_tasks=(Model_task.REGRESSION_TASK,),
        model_type=None,
        num_epochs=75,
        learning_rate=0.00003)


if __name__ == "__main__":
    main()

# =============================================================================
# USAGE GUIDE:
# =============================================================================
#
# 1. BASIC FINE-TUNING ON ENTIRE DATASET:
#    fine_tune_1_fold.fine_tune_handler(
#        data_type=Data_type.GUIDE_SEQ,
#        model_version="my_custom_model_v1",
#        pretrained_model_version="5_revision"
#    )
#
# 2. FINE-TUNING WITH CROSS-VALIDATION:
#    fine_tune_folds.fine_tune_handler(
#        data_type=Data_type.GUIDE_SEQ,
#        model_version="my_custom_model_cv",
#        pretrained_model_version="5_revision",
#        k_fold_number=5
#    )
#
# 3. COMMAND-LINE USAGE:
#    python fine_tune_1_fold.py \
#        --data_type GUIDE_SEQ \
#        --model_version my_finetuned_model \
#        --pretrained_model_version 5_revision \
#        --num_epochs 100 \
#        --learning_rate 0.00005
#
#    python fine_tune_folds.py \
#        --data_type GUIDE_SEQ \
#        --model_version my_finetuned_model_cv \
#        --pretrained_model_version 5_revision \
#        --k_fold_number 5 \
#        --num_epochs 50
#
# =============================================================================
# KEY PARAMETERS:
# =============================================================================
#
# data_type: Dataset to fine-tune on
#   - Data_type.CHANGE_SEQ: CHANGEseq dataset
#   - Data_type.GUIDE_SEQ: Full GUIDEseq dataset
#   - Data_type.FULL_GUIDE_SEQ: Expanded GUIDEseq dataset
#   - Data_type.NEW_GUIDE_SEQ: NewGUIDEseq dataset
#   - etc.
#
# model_version: Identifier for the fine-tuned model (used in file paths)
#   - Should be unique from existing model versions
#   - Used to organize saved models and results
#
# pretrained_model_version: Version of the model to fine-tune from
#   - Default: "5_revision" (best performing model)
#   - Should correspond to an existing saved model
#
# num_epochs: Number of epochs to train for
#   - Typical range: 30-150 depending on dataset size
#   - Smaller datasets may need fewer epochs
#
# learning_rate: Learning rate for the optimizer
#   - Typical range: 0.00001 to 0.001 for fine-tuning
#   - Smaller learning rates preserve pre-trained weights better
#   - Recommended: 0.00001-0.0001 for good fine-tuning
#
# num_ensembles: Number of ensemble members to train
#   - 1: Single model (faster, less robust)
#   - 3-5: Recommended for production use
#   - > 5: Diminishing returns, significantly slower
#
# k_fold_number: Number of folds for cross-validation
#   - 5: Fast, reasonable evaluation
#   - 10: More thorough evaluation (default)
#   - Higher values: More robust but slower
#
# model_tasks: Which prediction tasks to train for
#   - Model_task.CLASSIFICATION_TASK: Off-target presence (binary)
#   - Model_task.REGRESSION_TASK: Cleavage efficiency (continuous)
#   - Both: Train both tasks simultaneously (recommended)
#
# =============================================================================
# TIPS FOR EFFECTIVE FINE-TUNING:
# =============================================================================
#
# 1. Start with a low learning rate (0.00001-0.0001) to avoid catastrophic
#    forgetting of pre-trained weights.
#
# 2. Use relatively few epochs (30-100) to prevent overfitting on small
#    datasets. Monitor validation performance.
#
# 3. If dataset is very different from pre-training data, consider higher
#    learning rates (0.001-0.01) and more epochs.
#
# 4. Use cross-validation (fine_tune_folds) for datasets with < 200 samples
#    to get more reliable performance estimates.
#
# 5. Use sample_weight=True if your dataset has imbalanced positive/negative
#    examples.
#
# 6. Train multiple ensemble members (num_ensembles > 1) for production use
#    to improve robustness and calibration.
#
# 7. Save predictions and evaluate on independent test set not used for
#    fine-tuning to get true performance estimate.
#
# =============================================================================
