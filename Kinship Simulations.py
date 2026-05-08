import streamlit as st
import numpy as np
import matplotlib.pyplot as plt

st.title("Reproductive Success Simulation")

lam = st.sidebar.slider("lambda", 0.1, 5.0, 1.0, 0.1)
tau = st.sidebar.slider("tau", 0.1, 10.0, 2.0, 0.1)

T = st.sidebar.slider("T", 0.0, 15.0, 8.0, 0.1)
S = st.sidebar.slider("S", 0.0, 15.0, 5.0, 0.1)
P = st.sidebar.slider("P", 0.0, 10.0, 2.0, 0.1)
A = st.sidebar.slider("A", 0.0, 10.0, 1.0, 0.1)

a = st.sidebar.slider("a", 0.0, 5.0, 1.0, 0.1)
b = st.sidebar.slider("b", 0.0, 5.0, 1.0, 0.1)

c1 = st.sidebar.slider("c1", 0.0, 5.0, 1.0, 0.1)
c2 = st.sidebar.slider("c2", 0.1, 10.0, 3.0, 0.1)

m = st.sidebar.slider("m", 0.0, 1.0, 0.5, 0.1)

V = (S - P + A) / 2

valid = (
    T > S > (V + A) / 2
    and S > V > A
    and c2 > c1
    and tau > lam
)

if not valid:
    st.error("Parameter restrictions violated.")
    st.write(f"V = {V:.2f}")
    st.stop()

u1 = a + b + c1
u2 = a + b + c2

alphaA = min((T - S + V - u1) / (V - A), 1)
alphaI = max((T - S + V - u2) / (V - A), 0)

beta = np.linspace(0, 1, 500)

def B(beta):
    return lam * beta - (3 * tau * beta**2) / 4

def What(beta):
    return T - (S - V) - beta * (V - A)

def Fdist(beta):
    return (What(beta) - u1) / (c2 - c1)

def Wbar(beta):
    return (What(beta) + u1) / 2

def Rlow(beta):
    return (
        2 * B(beta)
        + S
        - (V - A) / 2
        + (m / 2) * (2*T - 2*S + A + V - u2 - u1)
    )

def Rmid(beta):
    return (
        2 * B(beta)
        + S
        - (V - A) / 2
        + m * Fdist(beta)
        * (T - Wbar(beta) - (S - V) - (V - A) / 2)
    )

def Rhigh(beta):
    return 2 * B(beta) + S - (V - A) / 2

fig, ax = plt.subplots(figsize=(9, 5))

ax.plot(beta, Rlow(beta), label="Integrated")
ax.plot(beta, Rmid(beta), label="Mixed")
ax.plot(beta, Rhigh(beta), label="Isolated")

ax.axvline(alphaI, linestyle="--", label=r"$\alpha_I$")
ax.axvline(alphaA, linestyle="--", label=r"$\alpha_A$")

ax.set_xlabel(r"$\beta$")
ax.set_ylabel(r"$R(\beta)$")
ax.legend()

st.pyplot(fig)

st.write(f"V = {V:.3f}")
st.write(f"alpha_I = {alphaI:.3f}")
st.write(f"alpha_A = {alphaA:.3f}")