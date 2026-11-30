# -*- coding: utf-8 -*-
"""
Created on Thus July 9 23:23:30 2024

@author: zhenglin
"""
from pathlib import Path
import os
input_dir = Path(__file__).resolve().parents[1] / 'inputs' / 'first_with_presleep'
output_dir = Path(__file__).resolve().parents[1] / 'outputs' / 'first_with_presleep'
output_dir.mkdir(parents=True, exist_ok=True)
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from sklearn.model_selection import train_test_split
from sklearn.metrics import accuracy_score,precision_score, recall_score, f1_score, roc_curve, roc_auc_score
from sklearn.utils import shuffle
from scipy import signal
import xgboost as xgb
import glob
from joblib import Parallel, delayed

AUC_all = []
acc_all = []
p_all = []
lower_bounds = []
upper_bounds = []
precision_all = []
recall_all = []
f1_score_all = []
y_test_all = []
y_pred_all = []

stage_path = str(input_dir / 'staging') + os.sep
files_all = str(input_dir / 'acceleration') + os.sep
all_data = glob.glob(files_all + '*.csv')
before_sleep = pd.DataFrame(np.zeros(120))
for h in np.arange(len(all_data)):
    norm_total_jerk = []
    raw_file = all_data[h]
    current_num = Path(raw_file).name.split('.')[0].split('_')[0]
    norm_total_jerk = []
    path_stage = stage_path + current_num +'_experts.txt'
    if os.path.exists(path_stage) and os.path.exists(raw_file):
        ann_dict = {'Art': -1, 'Wake': 0, 'N1': 1, 'N2': 2, 'N3': 3, 'REM': 4}
        ann = pd.read_csv(path_stage, sep='\t')
        ann.columns = ['stage', 'time']
        ann['time'] = round(ann['time'])
        hypno_ann = []
        for j in range(ann.shape[0]):
            temp_num = ann_dict[ann.loc[j, 'stage']]
            if j == 0:
                temp_time = ann.loc[j, 'time']
            else:
                temp_time = ann.loc[j, 'time'] - ann.loc[j - 1, 'time']
            for j in range(int(temp_time / 30)): hypno_ann.append(temp_num)
        hypno_ann = pd.DataFrame(pd.DataFrame(hypno_ann))
        hypno_30s = pd.concat([before_sleep, hypno_ann], axis=0)
        hypno_classfy = hypno_30s.applymap(lambda x: 1 if x != 0 else 0)
        watch_data_20 = pd.read_csv(raw_file)
        watch_data_20.columns = ['num','x','y','z']
        watch_data_20 = watch_data_20.drop('num',axis=1)
        factor = 5  # 从20 Hz降到4 Hz

        watch_data = watch_data_20.iloc[::factor, :]
        fs = 20  # 采样率
        group_size = 120 #手表每120个点平均作为30S的体动数据
        PS_size = 2

        # 提取数据，第一列为X轴加速度，第二列为y轴加速度，第三列为z轴加速度，采样率为4hz
        signal_x = watch_data.iloc[:, 0]
        signal_y = watch_data.iloc[:, 1]
        signal_z = watch_data.iloc[:, 2]

        t = np.arange(0, len(signal_x) * 0.25, 0.25)
        jerk_x = np.gradient(signal_x , t)
        jerk_y = np.gradient(signal_y , t)
        jerk_z = np.gradient(signal_z , t)
        # 将三个方向上的 jerk 的 jerk 数据相加，得到总的 jerk 数据
        for i in range(0, len(jerk_z)):
            group_jerk = np.sqrt(jerk_x[i]**2 + jerk_y[i]**2 + jerk_z[i]**2)
            norm_jerk = np.linalg.norm(group_jerk)
            norm_total_jerk.append(norm_jerk)

        norm_total_jerk = list(norm_total_jerk)
        norm_total_jerk = np.array(norm_total_jerk)
        #frequencies, psd = welch(norm_total_jerk)

        norm_total_jerk_s = []
        for i in range(0, len(norm_total_jerk), PS_size):
            triaxial_s = norm_total_jerk[i:i+PS_size]
            norm_total_jerk_s.append(triaxial_s)

        length = 60
        norm_total_jerk_s_30s = []
        for i in range(0, len(norm_total_jerk_s), length):
            triaxial_s = norm_total_jerk_s[i:i+length]
            norm_total_jerk_s_30s.append(triaxial_s)

        norm_total_jerk_s_30s = np.array(norm_total_jerk_s_30s)
        norm_total_jerk_s_30s= np.mean(norm_total_jerk_s_30s,axis = 2)

        PS_total_jerk = np.fft.fft(norm_total_jerk)

        real_part = np.real(PS_total_jerk)
        imaginary_part = np.imag(PS_total_jerk)

        fft_result = np.vstack((real_part,imaginary_part))
        fftdata = np.sqrt(np.sum(fft_result**2, axis=0))


        PS_total_jerk_s = []
        for i in range(0, len(fftdata), PS_size):
            triaxial_s = fftdata[i:i+PS_size]
            PS_total_jerk_s.append(triaxial_s)

        PS_total_jerk_30s = []
        for i in range(0, len(PS_total_jerk_s), length):
            triaxial_s = PS_total_jerk_s[i:i+length]
            PS_total_jerk_30s.append(triaxial_s)

        PS_total_jerk_30s = np.array(PS_total_jerk_30s)
        PS_total_jerk_30s = np.mean(PS_total_jerk_30s,axis = 2)


        x = PS_total_jerk_30s
        y = hypno_classfy

        # 划分数据集为训练集和测试集
        X_train, X_test, y_train, y_test = train_test_split(x, y, test_size=0.5, random_state=42)

        # 创建 XGBoost 分类器

        bool_hypno = (y_train == 1)
        count_ones = bool_hypno.sum().sum()
        bool_hypno = (y_train == 0)
        count_zeros = bool_hypno.sum().sum()
        radio = count_zeros/count_ones

        model= xgb .XGBClassifier(scale_pos_weight=radio, eval_metric='logloss')

        # 训练模型
        model.fit(X_train, y_train)

        # 预测测试集
        y_pred = model.predict(X_test)
        x_sleep = x[120:len(x),:]
        y_watch = model.predict(x_sleep)
        np.savetxt(str(output_dir) + os.sep + str(current_num) + '_watch_predict_stage.csv', y_watch, delimiter=",")
        # 计算准确率
        accuracy = accuracy_score(y_test, y_pred)
        acc_all.append(accuracy)
        print("准确率:", accuracy)

        precision = precision_score(y_test, y_pred)
        precision_all.append(precision)
        recall = recall_score(y_test, y_pred)
        recall_all.append(recall)
        f1 = f1_score(y_test, y_pred)
        f1_score_all.append(f1)



        print("Precision:", precision)
        print("Recall:", recall)
        print("F measure:", f1)

        y_test_all.append(y_test)
        y_pred_all.append(y_pred)
        # 计算 ROC 曲线和 AUC 值
        fpr, tpr, thresholds = roc_curve(y_test, y_pred)
        auc = roc_auc_score(y_test, y_pred)
        print(auc)
        AUC_all.append(auc)

        # 假设有100个被试

        n_permutations = 10000
        perm_auc = np.zeros(n_permutations)

        for i in range(n_permutations):
            y_perm = shuffle(y)
            x_train_perm, x_test_perm, y_train_perm, y_test_perm = train_test_split(x, y_perm, test_size=0.5, random_state=42)

            model.fit(x_train_perm, y_train_perm)
            y_perm_pred = model.predict(x_test_perm)
            perm_auc[i] = roc_auc_score(y_test_perm, y_perm_pred)
        lower_bounds.append(np.percentile(perm_auc, 5, axis=0))
        upper_bounds.append(np.percentile(perm_auc, 95, axis=0))
        # perm_xloading.shape (10000, 5)
        p_value = np.sum(perm_auc >= auc) / n_permutations
        print(f"Original AUC: {auc}")
        print(f"P-value: {p_value}")
        p_all.append(p_value)
        # # 绘制 ROC 曲线
        # plt.figure()
        # plt.plot(fpr, tpr, color='darkorange', lw=2, label='ROC curve (area = %0.2f)' % auc)
        # plt.plot([0, 1], [0, 1], color='navy', lw=2, linestyle='--')
        # plt.xlim([0.0, 1.0])
        # plt.ylim([0.0, 1.05])
        # plt.xlabel('False Positive Rate')
        # plt.ylabel('True Positive Rate')
        # plt.title('sub ' + str(h+1) +' result of classfication')
        # plt.legend(loc="lower right")
        # # plt.show()
    else:
        continue

    # 组件的索引，用于x轴
bounds_all = np.zeros((len(lower_bounds), 2))
bounds_all[:, 0] = np.array(lower_bounds)
bounds_all[:, 1] = np.array(upper_bounds)
np.savetxt(output_dir / 'auc_PS_weight.csv', AUC_all, delimiter=",")
np.savetxt(output_dir / 'acc_PS_weight.csv', acc_all, delimiter=",")
np.savetxt(output_dir / 'p_PS_weight.csv', p_all, delimiter=",")
np.savetxt(output_dir / 'bounds_PS_weight.csv', bounds_all, delimiter=",")
np.savetxt(output_dir / 'f1_PS_weight.csv', f1_score_all, delimiter=",")
np.savetxt(output_dir / 'precision_PS_weight.csv', precision_all, delimiter=",")
np.savetxt(output_dir / 'recall_PS_weight.csv', recall_all, delimiter=",")

# save list to pickle files
import pickle
file=open(output_dir / 'y_predict_all.pickle',"wb")
pickle.dump(y_pred_all,file)
file.close()
file=open(output_dir / 'y_test_all.pickle',"wb")
pickle.dump(y_test_all,file)
file.close()

