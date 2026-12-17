import os, threading, concurrent.futures.thread, multiprocessing, logging
if not hasattr(os,"register_at_fork"):
    os.register_at_fork=lambda **k: None
