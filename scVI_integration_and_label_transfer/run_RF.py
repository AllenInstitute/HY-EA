# run_RF.py
#
# Random-forest helpers called through reticulate by
# R/final_revision/2_label_transfer_QC/Step_4_RF_label_transfer_v3.R (snRNA-seq label transfer) and
# R/behavior_MERFISH/map_Ref_onto_Query_RF_MERFISH.R (behavior MERFISH label transfer).
# Only run_RF() is used for the paper: scikit-learn RandomForestClassifier with max_depth 20 and
# random_state 1 (the number of trees is passed by the caller). The balanced-bagging and model-bundle
# functions below are not used. Written by a colleague at the Allen Institute.
# Changes from the version used for the paper: this header and one comment (stratified split) reworded.

###########################################
# RF CLASSIFIER
###########################################
import pandas as pd
import numpy as np
import random

from sklearn.tree import DecisionTreeClassifier
from sklearn.ensemble import RandomForestClassifier
from imblearn.ensemble import BalancedRandomForestClassifier, BalancedBaggingClassifier
from imblearn.over_sampling import RandomOverSampler
from sklearn.dummy import DummyClassifier

import joblib

import warnings
import os

# 1. Suppress Python-level warnings (FutureWarnings, DeprecationWarnings, etc.)
warnings.filterwarnings("ignore")

# 2. Suppress lower-level C++ logs (important for some ML backends)
os.environ['PYTHONWARNINGS'] = 'ignore'


def save_model_bundle(bundle, filename):
    """Saves a nested list/dictionary of models to one file."""
    joblib.dump(bundle, filename)
    print(f"# Model bundle saved to {filename}")

def load_model_bundle(filename):
    """Loads and returns the model bundle."""
    return joblib.load(filename)


def run_RF(X_train, y_train, X_test, n_tree=20, max_depth=20, random_state=1, class_weight=None):
    # read in datda
    nn = int(n_tree)
    RF_train = RandomForestClassifier(n_estimators=nn, max_depth=max_depth, random_state=int(random_state),
                                      class_weight=class_weight)
    print("# Training the model on the training dataset")
    RF_train.fit(X_train, y_train)
    print("# performing predictions on the test dataset")
    y_test_pred = pd.DataFrame(RF_train.predict_proba(X_test), columns=RF_train.classes_)
    return y_test_pred 
    
def train_RF(X_train, y_train, n_tree=20, max_depth=20, random_state=1, class_weight=None):
    nn = int(n_tree)
    RF_train = RandomForestClassifier(n_estimators = nn, max_depth=max_depth, random_state=int(random_state),
               class_weight=class_weight)
    print("# Training the model on the training dataset")
    RF_train.fit(X_train, y_train)
    return RF_train


def predict_RF(RF_train, X_test):
    print("# performing predictions on the test dataset")
    y_test_pred = pd.DataFrame(RF_train.predict_proba(X_test), columns=RF_train.classes_)
    return y_test_pred 
    

import numpy as np
import pandas as pd
from sklearn.model_selection import train_test_split
from imblearn.ensemble import BalancedBaggingClassifier, BalancedRandomForestClassifier
from sklearn.tree import DecisionTreeClassifier
from imblearn.over_sampling import RandomOverSampler

def train_BBC_hybrid(X, y, test_size=0.1, n_tree=100, max_depth=20, random_state=42, upsampling_thr=400, n_jobs=-1):
    # 1. Standardize and Clean
    X = np.array(X)
    y = np.array(y).astype(str).flatten()
    
    # 2. Filter out "Singletons" (1 cell) because they break stratification
    unique, counts = np.unique(y, return_counts=True)
    valid_mask = np.isin(y, unique[counts >= 2])
    X_f, y_f = X[valid_mask], y[valid_mask]
    
    unique_f, counts_f = np.unique(y_f, return_counts=True)
    if len(unique_f) < 2:
        print(f"--- Warning: Only one class ({unique_f[0]}) remains. Returning Dummy Model. ---")
        # Create a model that always predicts the only available class
        model = DummyClassifier(strategy="constant", constant=unique_f[0])
        model.fit(X_f, y_f) # Dummy fit
        return model

    # 3. Decision Logic: Use RF for tiny classes, Bagging for larger ones
    is_tiny = np.any(counts_f < 10)
    
    # Split the data (smaller test_size helps tiny classes)
    X_train, X_test, y_train, y_test = train_test_split(
        X_f, y_f, test_size=test_size, stratify=y_f, random_state=random_state
    )

    if is_tiny:
        print(f"--- Using BalancedRandomForest (Tiny class detected) ---")
        # BRFC handles imbalance internally by downsampling the majority class 
        # in each bootstrap sample to match the minority.
        model = BalancedRandomForestClassifier(
            n_estimators=int(n_tree),
            max_depth=max_depth,
            random_state=random_state,
            replacement=True,
            sampling_strategy='auto',
            n_jobs=n_jobs
        )
    else:
        #print(f"--- Using BalancedBagging (Sufficient samples) ---")
        train_counts = pd.Series(y_train).value_counts()
        sampling_targets = {label: max(int(count), upsampling_thr) for label, count in train_counts.items()}
        
        model = BalancedBaggingClassifier(
            estimator=DecisionTreeClassifier(max_depth=max_depth),
            n_estimators=int(n_tree),
            sampler=RandomOverSampler(sampling_strategy=sampling_targets, random_state=random_state),
            random_state=random_state,
            n_jobs=n_jobs
        )

    model.fit(X_train, y_train)
    return model

#    return {"model": model, "X_test": X_test, "y_test": y_test, "status": "success", "type": "RF" if is_tiny else "Bagging"}

def train_BBC_stratified(X, y, test_size=0.2, n_tree=100, max_depth=20, random_state=42, upsampling_thr=400, n_jobs=-1):
    """
    Splits data stratifically and trains a BalancedBaggingClassifier.
    """
    # 1. Perform Stratified Split
    # This ensures y_train has the same class proportions as the original y
    X_train, X_test, y_train, y_test = train_test_split(
        X, y, 
        test_size=test_size, 
        stratify=y, # keeps the class proportions in both splits
        random_state=random_state
    )

    # 2. Define the custom sampling strategy for the training set
    train_counts = pd.Series(y_train).value_counts()
    sampling_targets = {
        label_idx: max(count, upsampling_thr)
        for label_idx, count in train_counts.items()
    }

    # 3. Initialize the Sampler
    custom_sampler = RandomOverSampler(
        sampling_strategy=sampling_targets,
        random_state=random_state
    )

    # 4. Initialize and Train the BalancedBaggingClassifier
    model = BalancedBaggingClassifier(
        estimator=DecisionTreeClassifier(max_depth=max_depth),
        n_estimators=int(n_tree),
        sampler=custom_sampler,
        random_state=random_state,
        n_jobs=n_jobs
    )

    model.fit(X_train, y_train)
    
    # Return both the model and the test sets for evaluation
    return model, X_test, y_test


def train_BBC(X_train, y_train, n_tree=100, max_depth=20, random_state=42, upsampling_thr=400, n_jobs=-1):
    """
    Trains a BalancedBaggingClassifier using a custom RandomOverSampler.
    """
    #print(f"# Preparing Custom Sampler (Threshold: {upsampling_thr})")
    
    # 1. Define the custom sampling strategy
    train_counts = pd.Series(y_train).value_counts()
    sampling_targets = {
        label_idx: max(count, upsampling_thr) 
        for label_idx, count in train_counts.items()
    }
    
    # 2. Initialize the Sampler
    custom_sampler = RandomOverSampler(
        sampling_strategy=sampling_targets, 
        random_state=random_state
    )
    
    # 3. Initialize the BalancedBaggingClassifier
    # We pass the custom_sampler to the 'sampler' parameter
    model = BalancedBaggingClassifier(
        estimator=DecisionTreeClassifier(max_depth=max_depth),
        n_estimators=int(n_tree),
        sampler=custom_sampler,
        random_state=random_state,
        n_jobs=n_jobs
    )
    
    #print("# Training BalancedBaggingClassifier with Custom Sampler")
    model.fit(X_train, y_train)
    return model

def predict_BBC(model, X_test):
    """Predicts probabilities using the trained BalancedBagging model."""
    #print("# Performing predictions on test dataset")
    import pandas as pd
    # 1. Force X_test to be a DataFrame so we can handle indices
    if not isinstance(X_test, pd.DataFrame):
        X_test = pd.DataFrame(X_test)
        
    #print("# Performing predictions on test dataset")
    probs = model.predict_proba(X_test)
    
    # 2. Return a DataFrame using the index from X_test
    return pd.DataFrame(probs, columns=model.classes_, index=X_test.index)


def run_BBC(X_train, y_train, X_test, **kwargs):
    """Helper to train and predict in one step."""
    model = train_BBC(X_train, y_train, **kwargs)
    return predict_BBC(model, X_test)

