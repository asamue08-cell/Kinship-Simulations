import streamlit as st
import numpy as np
import matplotlib.pyplot as plt

st.title("Reproductive Success Simulation")

lam = st.sidebar.number_input("lambda", 0.1, 5.0, 1.0, 0.01)
tau = st.sidebar.number_input("tau", 0.1, 10.0, 2.0, 0.01)

T = st.sidebar.number_input("T", 0.0, 15.0, 8.0, 0.01)
S = st.sidebar.number_input("S", 0.0, 15.0, 5.0, 0.01)
P = st.sidebar.number_input("P", 0.0, 10.0, 2.0, 0.01)
A = st.sidebar.number_input("A", 0.0, 10.0, 1.0, 0.01)

a = st.sidebar.number_input("a", 0.0, 5.0, 1.0, 0.01)
b = st.sidebar.number_input("b", 0.0, 5.0, 1.0, 0.01)

c1 = st.sidebar.number_input("c1", 0.0, 5.0, 1.0, 0.01)
c2 = st.sidebar.number_input("c2", 0.1, 10.0, 3.0, 0.01)

m = st.sidebar.number_input("m", 0.0, 1.0, 0.5, 0.01)

V = (S - P + A) / 2

valid = (
    S > (V + A) / 2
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

alpha_star = (2 * lam) / (3 * tau)

alpha_tilde = (
    2 * lam
    + (m * (V - A)**2) / (2 * (c2 - c1))
) / (
    3 * tau
    + (m * (V - A)**2) / (c2 - c1)
)

def R_base(beta):
    return (
        2 * lam * beta
        - (3 / 2) * tau * beta**2
        + S
        - (V - A) / 2
    )

R_alpha_star = R_base(alpha_star)

transfer_term = 2 * T - 2 * S + A + V - u1 - u2



RC_tilde = (
    R_base(alpha_tilde)
    + (
        m
        * (
            T
            - (S - V)
            - alpha_tilde * (V - A)
            - u1
        )
        / (2 * (c2 - c1))
    )
    * (
        T
        - S
        + A
        - u1
        + alpha_tilde * (V - A)
    )
)

RC_star = (
    R_base(alpha_star)
    + (m / 2)
    * (
        2 * T
        - 2 * S
        + A
        + V
        - u2
        - u1
    )
)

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

mixed_migration = m * Fdist(alpha_tilde)

integrated_migration = m

autarkic_migration = 0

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

st.write(f"alpha* = {alpha_star:.3f}")
st.write(f"alpha_tilde = {alpha_tilde:.3f}")

st.write(f"Connected Mixed Economy: RC(alpha_tilde) = {RC_tilde:.3f}")

st.write(f"Connected Integrated Economy: RC(alpha_star) = {RC_star:.3f}")

st.write(f"Isolated Economy: R(alpha_star) = {R_alpha_star:.3f}")

st.write(f"2T-2S+A+V-u1-u2 = {transfer_term:.3f}")

st.write(
    f"Mixed Economy Migration: {mixed_migration:.3f}"
)

st.write(
    f"Integrated Economy Migration: {integrated_migration:.3f}"
)

st.write(
    f"Autarkic Migration: {autarkic_migration:.3f}"
)
