"""
This module provides functions for fine-tuning existing models on a new dataset
without using cross-validation (training on entire dataset).

Fine-tuning allows you to adapt pre-trained models to a new dataset or task
by continuing training from existing model weights.
"""

import argparse
import os
import random
import numpy as np

# Set environment variable for TensorFlow determinism before importing TensorFlow
os.environ['TF_DETERMINISTIC_OPS'] = '1'
os.environ['TF_CUDNN_DETERMINISTIC'] = '1'

import tensorflow as tf

from OT_deep_score_src.general_utilities import Model_type, Data_type, Encoding_type, Model_task, SEED
from train_and_predict_scripts.utilities import TrainModelSpec, fine_tune_main


def fine_tune_on_one_dataset(
        model_version, model_parameters, include_distance_feature, sample_weight,
        encoding_type, read_threshold, aligned, data_types_to_exclude, data_type, model_type):
    """
    Generates fine-tuning model specifications for model trained on a single dataset.

    Args:
        model_version (str):  String representing the model version for fine-tuned model.
        model_parameters (dict): A dictionary containing model-specific parameters.
        include_distance_feature (bool): If True, includes the distance feature in fine-tuning.
        sample_weight (bool): If True, uses sample weights during fine-tuning.
        encoding_type (Encoding_type): Type of encoding.
        read_threshold (int): Threshold for filtering off-targets by read count.
        aligned (bool): Indicates whether the sequences are aligned.
        data_types_to_exclude (list of Data_type or None):  Dataset types to exclude sgRNAs from.
        data_type (Data_type):  The dataset type to fine-tune on.
        model_type (Model_type or None): If specified, fine-tunes only this model type.
                                         Otherwise, fine-tunes all supported types.

    Returns:
        list: A list of `TrainModelSpec` objects, each representing a fine-tuning configuration.
    """
    if model_type is None:
        c_model_types = [Model_type.C_1, Model_type.C_2, Model_type.C_3]
    elif model_type != Model_type.XGBOOST:
        c_model_types = [model_type]
    else:
        c_model_types = []
    fine_tune_model_spec_list = []

    fine_tune_model_spec_list.extend([
        TrainModelSpec(
            model_type=c_model_type, predict_distance=False, model_version=model_version,
            model_parameters=model_parameters,
            include_distance_feature=include_distance_feature, sample_weight=sample_weight,
            encoding_type=encoding_type, flat_encoding=False,
            data_type=data_type, data_types_to_exclude=data_types_to_exclude,
            read_threshold=read_threshold, aligned=aligned, continue_train=True) for c_model_type in c_model_types
            ])
    if model_type is None or model_type == Model_type.XGBOOST:
        fine_tune_model_spec_list.append(
                TrainModelSpec(
                    model_type=Model_type.XGBOOST, predict_distance=False,
                    model_version=model_version, model_parameters=None,
                    include_distance_feature=include_distance_feature, sample_weight=sample_weight,
                    encoding_type=encoding_type, flat_encoding=True,
                    data_type=data_type, data_types_to_exclude=data_types_to_exclude,
                    read_threshold=read_threshold, aligned=aligned, continue_train=True)
            )

    return fine_tune_model_spec_list


def validate_args_params(model_version, data_type, data_types_to_exclude, pretrained_model_version, model_type):
    """
    Validates arguments and sets model parameters based on the model version.

    Args:
        model_version (str): String representing the new fine-tuned model version.
        data_type (Data_Type): The dataset type to fine-tune on.
        data_types_to_exclude (Data_type or None): Dataset types to exclude sgRNAs from.
                                                   This function supports only one dataset to exclude.
        pretrained_model_version (str): Version of the pre-trained model to fine-tune from.
        model_type (Model_type or None): If specified, fine-tunes only this model type.

    Returns:
        tuple:
            * model_parameters (dict): Model-specific parameters.
            * model_version (str): Updated model version for fine-tuned model.
            * data_types_to_exclude (list of Data_type): List of datasets to exclude.

    Raises:
        ValueError: If more than one data type is specified for exclusion.
    """
    # Get model parameters based on version
    from train_1_fold import validate_args_params as get_model_params
    model_parameters, _, data_types_to_exclude = get_model_params(
        model_version, data_type, data_types_to_exclude, False, model_type)

    # Update version to indicate fine-tuning
    if data_types_to_exclude is not None and len(data_types_to_exclude) > 0:
        model_version = "{}_finetune_from_{}".format(model_version, pretrained_model_version)
    else:
        model_version = "{}_finetune_from_{}".format(model_version, pretrained_model_version)

    return model_parameters, model_version, data_types_to_exclude


def fine_tune_handler(
        read_threshold=0, sample_weight=False, data_type=Data_type.GUIDE_SEQ,
        data_types_to_exclude=None, model_version="5_revision", num_ensembles=1,
        pretrained_model_version="5_revision", model_tasks=(Model_task.CLASSIFICATION_TASK,),
        model_type=None, num_epochs=50, learning_rate=0.0001):
    """
    Handler function for fine-tuning models on a single dataset (no cross-validation).

    This function orchestrates the fine-tuning process by:
    1. Validating input parameters
    2. Creating model specifications for fine-tuning
    3. Calling the fine_tune_main function to execute fine-tuning

    Args:
        read_threshold (int, optional): Threshold for filtering off-targets by read count. Defaults to 0.
        sample_weight (bool, optional): Whether to use sample weights. Defaults to False.
        data_type (Data_type, optional): Dataset to fine-tune on. Defaults to Data_type.GUIDE_SEQ.
        data_types_to_exclude (list of Data_type or None, optional): Dataset types to exclude sgRNAs from.
                                                                     Defaults to None.
        model_version (str, optional): Version identifier for the fine-tuned model. Defaults to "5_revision".
        num_ensembles (int, optional): Number of ensemble members to fine-tune. Defaults to 1.
        pretrained_model_version (str, optional): Version of pre-trained model to load. Defaults to "5_revision".
        model_tasks (tuple of Model_task, optional): Tasks to fine-tune for (classification, regression, or both).
                                                     Defaults to (CLASSIFICATION_TASK,).
        model_type (Model_type or None, optional): Specific model type to fine-tune. If None, fine-tunes all.
                                                   Defaults to None.
        num_epochs (int, optional): Number of epochs for fine-tuning. Defaults to 50.
        learning_rate (float, optional): Learning rate for fine-tuning optimizer. Defaults to 0.0001.

    Example:
        >>> fine_tune_handler(
        ...     data_type=Data_type.FULL_GUIDE_SEQ,
        ...     model_version="5_revision_custom",
        ...     pretrained_model_version="5_revision",
        ...     num_ensembles=1,
        ...     model_tasks=(Model_task.CLASSIFICATION_TASK, Model_task.REGRESSION_TASK),
        ...     num_epochs=100,
        ...     learning_rate=0.00005
        ... )
    """
    # Validate and get model parameters
    model_parameters, model_version, data_types_to_exclude = validate_args_params(
        model_version, data_type, data_types_to_exclude, pretrained_model_version, model_type)

    # Generate fine-tuning model specifications
    fine_tune_model_spec_list = fine_tune_on_one_dataset(
        model_version=model_version, model_parameters=model_parameters,
        include_distance_feature=False, sample_weight=sample_weight,
        encoding_type=Encoding_type.ONE_HOT, read_threshold=read_threshold,
        aligned=True, data_types_to_exclude=data_types_to_exclude,
        data_type=data_type, model_type=model_type)

    # Execute fine-tuning for each ensemble member
    for ensemble_idx in range(num_ensembles):
        print(f"\n{'='*80}")
        print(f"Fine-tuning ensemble member {ensemble_idx + 1}/{num_ensembles}")
        print(f"{'='*80}\n")

        # Update model version to include ensemble index
        for spec in fine_tune_model_spec_list:
            if num_ensembles > 1:
                spec.model_version = f"ensemble_{ensemble_idx}_{model_version}"

        # Execute fine-tuning
        fine_tune_main(
            fine_tune_model_spec_list,
            pretrained_model_version=pretrained_model_version,
            model_tasks=model_tasks,
            num_epochs=num_epochs,
            learning_rate=learning_rate)


def main():
    """
    Main entry point for command-line fine-tuning.

    Example command:
        python fine_tune_1_fold.py \\
            --data_type GUIDE_SEQ \\
            --model_version 5_revision_custom \\
            --pretrained_model_version 5_revision \\
            --num_epochs 50 \\
            --learning_rate 0.00005
    """
    parser = argparse.ArgumentParser(
        description="Fine-tune CRISPR-Bulge models on a new dataset")

    parser.add_argument("--read_threshold", type=int, default=0,
                        help="Threshold for filtering off-targets by read count (default: 0)")
    parser.add_argument("--sample_weight", action="store_true",
                        help="Use sample weights during fine-tuning")
    parser.add_argument("--data_type", type=str, default="GUIDE_SEQ",
                        help="Dataset to fine-tune on (default: GUIDE_SEQ)")
    parser.add_argument("--data_types_to_exclude", type=str, nargs='*', default=None,
                        help="Dataset types to exclude from fine-tuning (e.g., RHAMP_SEQ)")
    parser.add_argument("--model_version", type=str, default="5_revision_custom",
                        help="Version identifier for the fine-tuned model (default: 5_revision_custom)")
    parser.add_argument("--pretrained_model_version", type=str, default="5_revision",
                        help="Version of pre-trained model to load (default: 5_revision)")
    parser.add_argument("--num_ensembles", type=int, default=1,
                        help="Number of ensemble members to fine-tune (default: 1)")
    parser.add_argument("--num_epochs", type=int, default=50,
                        help="Number of epochs for fine-tuning (default: 50)")
    parser.add_argument("--learning_rate", type=float, default=0.0001,
                        help="Learning rate for fine-tuning optimizer (default: 0.0001)")
    parser.add_argument("--model_type", type=str, default=None,
                        help="Specific model type to fine-tune (C_1, C_2, C_3, or XGBOOST)")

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

    # Convert data_types_to_exclude strings to enums
    data_types_to_exclude = None
    if args.data_types_to_exclude:
        data_types_to_exclude = [
            getattr(Data_type, dt, None) for dt in args.data_types_to_exclude
        ]
        data_types_to_exclude = [dt for dt in data_types_to_exclude if dt is not None]
        if not data_types_to_exclude:
            data_types_to_exclude = None

    # Convert model_type string to enum
    model_type = None
    if args.model_type:
        model_type = getattr(Model_type, args.model_type, None)

    # Execute fine-tuning
    fine_tune_handler(
        read_threshold=args.read_threshold,
        sample_weight=args.sample_weight,
        data_type=data_type,
        data_types_to_exclude=data_types_to_exclude,
        model_version=args.model_version,
        pretrained_model_version=args.pretrained_model_version,
        num_ensembles=args.num_ensembles,
        num_epochs=args.num_epochs,
        learning_rate=args.learning_rate,
        model_type=model_type)


if __name__ == "__main__":
    main()
