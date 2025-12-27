import math
import numpy as np
import matplotlib.pyplot as plt

# Fonctions du sujet
def f1(x): return math.exp(x) - 3*x
def f1p(x): return math.exp(x) - 3

def f2(x): return x**3 - 4*x + 1
def f2p(x): return 3*x**2 - 4

# Méthodes
def newton(f, fprime, x0, eps):
    errors=[]; it=0
    while True:
        x1 = x0 - f(x0)/fprime(x0)
        errors.append(abs(f(x1)))
        if abs(x1-x0)<eps: return x1, it, errors
        x0=x1; it+=1

def secante(f, x0, x1, eps):
    errors=[]; it=0
    while True:
        x2 = x1 - f(x1)*(x1-x0)/(f(x1)-f(x0))
        errors.append(abs(f(x2)))
        if abs(x2-x1)<eps: return x2, it, errors
        x0,x1=x1,x2; it+=1

def dichotomie(f, a, b, eps):
    errors=[]; it=0
    while (b-a)/2 > eps:
        m = (a+b)/2
        errors.append(abs(f(m)))
        if f(a)*f(m)<=0: b=m
        else: a=m
        it+=1
    return m, it, errors

def point_fixe(g, x0, eps):
    errors=[]; it=0
    while True:
        x1 = g(x0)
        errors.append(abs(x1-x0))
        if abs(x1-x0)<eps: return x1, it, errors
        x0=x1; it+=1

# Tests + graphes
def test_equation(f,fprime,g,a,b,eps,title):
    rN,iN,eN = newton(f,fprime,(a+b)/2,eps)
    rS,iS,eS = secante(f,a,b,eps)
    rD,iD,eD = dichotomie(f,a,b,eps)
    rP,iP,eP = point_fixe(g,(a+b)/2,eps)

    print("\n",title)
    print("Newton     :", rN, "iteration:", iN)
    print("Sécante    :", rS, "iteration:", iS)
    print("Dichotomie :", rD, "iteration:", iD)
    print("Point fixe :", rP, "iteration:", iP)

    plt.figure()
    plt.semilogy(eN,label="Newton")
    plt.semilogy(eS,label="Sécante")
    plt.semilogy(eD,label="Dichotomie")
    plt.semilogy(eP,label="Point Fixe")
    plt.title("Convergence - " + title)
    plt.xlabel("Itérations")
    plt.ylabel("Erreur")
    plt.legend()
    plt.grid()
    plt.show()


eps=1e-6
print("===== Résolution numérique =====")

test_equation(f1,f1p,lambda x: math.exp(x)/3,0,1,eps,"e^x - 3x = 0")
test_equation(f2,f2p,lambda x: (x**3+1)/4,0,1,eps,"x^3 - 4x + 1 = 0")

print("===== Fin =====")
