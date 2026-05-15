@echo off
g++ -std=c++20 -O2 -pipe -Wall -Wextra -march=native benchmark.cpp -o factor_benchmark.exe
if errorlevel 1 exit /b 1
if not exist data mkdir data
factor_benchmark.exe %*
