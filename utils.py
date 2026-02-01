import os
os.environ['PYTHONHASHSEED'] = '0'

import pandas as pd
from OT_deep_score_src.evaluate_utilities import measure_clevage_acc
from OT_deep_score_src.general_utilities import Data_type, Model_task, Model_type
from train_and_predict_scripts import predict_config
from OT_deep_score_src.dataset_utilities import order_sg_rnas
from train_and_predict_scripts.utilities import ensemble_predict

def predict_config_wrapper():
    for ensemble_componet_i in range(5):
            predict_config.main(
                version="5_revision_normalized_ensemble_{}".format(ensemble_componet_i), setting_number=5,
                model_types=(Model_type.C_3,),
                model_tasks=(Model_task.REGRESSION_TASK,))

def ensemble_predict_wrapper():
    ensemble_predict(
        ensemble_components_file_path_and_name_list=[
        "files/bulges/1_folds/example/5_revision_ensemble_0_exclude_RHAMPseq_continue_from_change_seq/"
        "read_ts_0/cleavage_models/aligned/FullGUIDEseq/regression/c_3/"
        "ln_x_plus_one_trans/model_fold_0".format(i) for i in range(5)],
        dataset_df="files/datasets/GUIDE-seq-2/include_on_targets/GUIDE-seq-2_CR_Lazzarotto_2020_dataset_stratified.csv")

    
def measure_clevage_acc_wrapper(prediction_file_name):
    return measure_clevage_acc(
        prediction_file_name=prediction_file_name,
        models=["c_3-thReads-0-Regression-seq", ],
        only_bulges=False,
        only_mismatches=False,
        model_task=Model_task.REGRESSION_TASK
    )

def measure_clevage_acc_per_ensemble_wrapper(prediction_file_name):
    return measure_clevage_acc(
        prediction_file_name=prediction_file_name,
        models=[f"c_3-thReads-0-Regression-seq_ensemble_{i}" for i in range(5)],
        only_bulges=False,
        only_mismatches=False,
        model_task=Model_task.REGRESSION_TASK
    )

def concat_ensemble_results():
    pred_col = "c_3-thReads-0-Regression-seq"
    base_df = None

    for i in range(5):
        filename = (
            f"predictions_NewGUIDEseq_cleavage_v5_revision_normalized_ensemble_{i}_"
            f"exclude_NewGUIDEseq_continue_from_change_seq_folds_1.csv"
        )
        df = pd.read_csv(filename)

        if i == 0:
            base_df = df.copy()
            base_df.rename(
                columns={pred_col: f"{pred_col}_ensemble_{i}"},
                inplace=True
            )
        else:
            base_df[f"{pred_col}_ensemble_{i}"] = df[pred_col]

    output_file = "predictions_5_revision_normalized_ensemble_final.csv"
    base_df.to_csv(output_file, index=False)

    return output_file

def order_sg_rnas_wrapper(data_type: Data_type):
    order_sg_rnas(data_type=data_type)