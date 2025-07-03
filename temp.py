import os
import pandas as pd
import pickle


def main():
    check_point_file = "checkpoint.pkl"
    if os.path.exists(check_point_file):
        with open(check_point_file, 'rb') as f:
            # 是一个列表，每个元素是一个 dict（或 pd.Series.to_dict()）
            processed_rows = pickle.load(f)

    results_df = pd.DataFrame(processed_rows)
    results_df.to_csv("c13_mix.csv", sep=',', index=False)


if __name__ == "__main__":
    main()
