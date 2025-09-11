#!/usr/local/bin/python3.5

import subprocess
import signal,os
from multiprocessing import Pool

timeout = 800000
workers = 25

def run(cmd):
        proc = subprocess.Popen(cmd, shell=True)
        try:
                outs, errs = proc.communicate(timeout=timeout)
        except subprocess.TimeoutExpired:
                print('Excedeed timeout for ' + cmd)
                proc.kill()

if __name__ == '__main__':
        commands = []
        f = open('BATCH_MULTI_01', 'r')
        for line in f:
                line_clean = line.rstrip('\n')
                commands.append(line_clean)
        f.close()

        print(str(commands))

        p = Pool(workers)
        p.map(run, commands)


