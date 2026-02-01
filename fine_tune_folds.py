"""
This module provides functions for fine-tuning existing models using k-fold cross-validation.

Fine-tuning with cross-validation allows you to adapt pre-trained models to a new dataset
while properly evaluating performance through cross-validation folds.
"""

import argparse
import tensorflow as tf

from train_and_predict_scripts.utilities import TrainModelSpec, fine_tune_main
from OT_deep_score_src.general_utilities import Model_type, Data_type, Encoding_type, Model_task


def fine_tune_on_guide_seq_or_change_seq_specs(
        model_version, model_parameters, include_distance_feature, sample_weight,
        encoding_type, read_threshold, aligned, data_type):
    """
    Generates fine-tuning model specifications for CHANGE-seq or GUIDE-seq datasets
    using cross-validation.

    Args:
        model_version (str):  A string identifier for the fine-tuned model version.
        model_parameters (dict): A dictionary containing model-specific parameters.
        include_distance_feature (bool): If True, includes the distance feature in fine-tuning.
        sample_weight (bool): If True, uses sample weights during fine-tuning.
        encoding_type (Encoding_type):  The encoding type.
        read_threshold (int): Threshold for filtering off-targets by read count.
        aligned (bool): Indicates whether the sequences are aligned.
        data_type (Data_type):  The dataset type (CHANGE-seq or GUIDE-seq).

    Returns:
        list: A list of `TrainModelSpec` objects for cross-validation fine-tuning.
    """
    fine_tune_model_spec_list = [
        TrainModelSpec(
            model_type=model_type, predict_distance=False, model_version=model_version,
            model_parameters=model_parameters,
            include_distance_feature=include_distance_feature, sample_weight=sample_weight,
            encoding_type=encoding_type, flat_encoding=False,
            read_threshold=read_threshold, aligned=aligned,
            data_type=data_type, continue_train=True) for model_type in [
                Model_type.C_1, Model_type.C_2, Model_type.C_3]]
    fine_tune_model_spec_list.append(
        TrainModelSpec(
            model_type=Model_type.XGBOOST, predict_distance=False, model_version=model_version,
            model_parameters=None,
            include_distance_feature=include_distance_feature, sample_weight=sample_weight,
            encoding_type=encoding_type, flat_encoding=True,
            read_threshold=read_threshold, aligned=aligned,
            data_type=data_type, continue_train=True))

    return fine_tune_model_spec_list


def validate_args_params(model_version, data_type):
    """
    Validates arguments for fine-tuning with cross-validation.

    Args:
        model_version (str): String representing the fine-tuned model version.
        data_type (Data_Type): The dataset type to fine-tune on.

    Returns:
        tuple:
            * model_parameters (dict): Model-specific parameters.
            * model_version (str): Potentially updated model version.
    """
    from train_folds import validate_args_params as validate_folds
    model_parameters, model_version, _ = validate_folds(model_version, data_type)

    return model_parameters, model_version


def fine_tune_handler(
        read_threshold=0, sample_weight=False, data_type=Data_type.GUIDE_SEQ,
        model_version="5_revision_custom", num_ensembles=1,
        pretrained_model_version="5_revision", model_tasks=(Model_task.CLASSIFICATION_TASK,),
        num_epochs=50, learning_rate=0.0001, k_fold_number=10):
    """
    Handler function for fine-tuning models using k-fold cross-validation.

    This function orchestrates the cross-validation fine-tuning process by:
    1. Validating input parameters
    2. Creating model specifications for each fold
    3. Calling the fine_tune_main function with cross-validation parameters

    Args:
        read_threshold (int, optional): Threshold for filtering off-targets by read count. Defaults to 0.
        sample_weight (bool, optional): Whether to use sample weights. Defaults to False.
        data_type (Data_type, optional): Dataset to fine-tune on. Defaults to Data_type.GUIDE_SEQ.
        model_version (str, optional): Version identifier for the fine-tuned model. Defaults to "5_revision_custom".
        num_ensembles (int, optional): Number of ensemble members to fine-tune. Defaults to 1.
        pretrained_model_version (str, optional): Version of pre-trained model to load. Defaults to "5_revision".
        model_tasks (tuple of Model_task, optional): Tasks to fine-tune for. Defaults to (CLASSIFICATION_TASK,).
        num_epochs (int, optional): Number of epochs for fine-tuning. Defaults to 50.
        learning_rate (float, optional): Learning rate for fine-tuning optimizer. Defaults to 0.0001.
        k_fold_number (int, optional): Number of folds for cross-validation. Defaults to 10.

    Example:
        >>> fine_tune_handler(
        ...     data_type=Data_type.GUIDE_SEQ,
        ...     model_version="5_revision_custom_cv",
        ...     pretrained_model_version="5_revision",
        ...     num_ensembles=1,
        ...     model_tasks=(Model_task.CLASSIFICATION_TASK, Model_task.REGRESSION_TASK),
        ...     k_fold_number=5,
        ...     num_epochs=50,
        ...     learning_rate=0.00005
        ... )
    """
    # Validate and get model parameters
    model_parameters, model_version = validate_args_params(model_version, data_type)

    # Update version to indicate fine-tuning with cross-validation
    model_version = f"{model_version}_finetune_cv_from_{pretrained_model_version}"

    # Generate fine-tuning model specifications
    fine_tune_model_spec_list = fine_tune_on_guide_seq_or_change_seq_specs(
        model_version=model_version, model_parameters=model_parameters,
        include_distance_feature=False, sample_weight=sample_weight,
        encoding_type=Encoding_type.ONE_HOT, read_threshold=read_threshold,
        aligned=True, data_type=data_type)

    # Execute fine-tuning for each ensemble member
    for ensemble_idx in range(num_ensembles):
        print(f"\n{'='*80}")
        print(f"Fine-tuning ensemble member {ensemble_idx + 1}/{num_ensembles} (cross-validation)")
        print(f"{'='*80}\n")

        # Update model version to include ensemble index if multiple ensembles
        for spec in fine_tune_model_spec_list:
            if num_ensembles > 1:
                spec.model_version = f"ensemble_{ensemble_idx}_{model_version}"

        # Execute fine-tuning with cross-validation
        fine_tune_main(
            fine_tune_model_spec_list,
            pretrained_model_version=pretrained_model_version,
            model_tasks=model_tasks,
            k_fold_number=k_fold_number,
            load_predefined_folds=False,
            num_epochs=num_epochs,
            learning_rate=learning_rate)


def main():
    """
    Main entry point for command-line fine-tuning with cross-validation.

    Example command:
        python fine_tune_folds.py \\
            --data_type GUIDE_SEQ \\
            --model_version 5_revision_custom_cv \\
            --pretrained_model_version 5_revision \\
            --k_fold_number 5 \\
            --num_epochs 50 \\
            --learning_rate 0.00005
    """
    parser = argparse.ArgumentParser(
        description="Fine-tune CRISPR-Bulge models using k-fold cross-validation")

    parser.add_argument("--read_threshold", type=int, default=0,
                        help="Threshold for filtering off-targets by read count (default: 0)")
    parser.add_argument("--sample_weight", action="store_true",
                        help="Use sample weights during fine-tuning")
    parser.add_argument("--data_type", type=str, default="GUIDE_SEQ",
                        help="Dataset to fine-tune on (default: GUIDE_SEQ)")
    parser.add_argument("--model_version", type=str, default="5_revision_custom_cv",
                        help="Version identifier for the fine-tuned model (default: 5_revision_custom_cv)")
    parser.add_argument("--pretrained_model_version", type=str, default="5_revision",
                        help="Version of pre-trained model to load (default: 5_revision)")
    parser.add_argument("--num_ensembles", type=int, default=1,
                        help="Number of ensemble members to fine-tune (default: 1)")
    parser.add_argument("--k_fold_number", type=int, default=10,
                        help="Number of folds for cross-validation (default: 10)")
    parser.add_argument("--num_epochs", type=int, default=50,
                        help="Number of epochs for fine-tuning (default: 50)")
    parser.add_argument("--learning_rate", type=float, default=0.0001,
                        help="Learning rate for fine-tuning optimizer (default: 0.0001)")

    args = parser.parse_args()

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

    # Convert data_type string to enum
    data_type = getattr(Data_type, args.data_type, Data_type.GUIDE_SEQ)

    # Execute fine-tuning with cross-validation
    fine_tune_handler(
        read_threshold=args.read_threshold,
        sample_weight=args.sample_weight,
        data_type=data_type,
        model_version=args.model_version,
        pretrained_model_version=args.pretrained_model_version,
        num_ensembles=args.num_ensembles,
        k_fold_number=args.k_fold_number,
        num_epochs=args.num_epochs,
        learning_rate=args.learning_rate)


if __name__ == "__main__":
    main()
