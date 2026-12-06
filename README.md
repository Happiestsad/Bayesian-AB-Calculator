# 📊 Bayesian A/B Calculator

🌐 **Live Demo:** [View Website](https://happiestsad.github.io/Bayesian-AB-Calculator/)

A lightweight, zero-dependency, browser-based web application for planning, running, and analyzing A/B tests using **Bayesian statistics**. 

Unlike traditional frequentist calculators that rely on confusing *p-values* and rigid sample sizes, this tool provides intuitive, actionable probabilities—such as the exact likelihood that Variant B outperforms Variant A, expected uplift, and risk of choosing the wrong variant.

---

## ✨ Features

* **Bayesian A/B Analysis (`src/bayesian.js`):** Calculate the exact probability that Variant B beats Variant A, expected lift, and credible intervals using Beta-Binomial conjugate priors.
* **Sample Size & Duration Planner (`src/sampleSize.js`):** Estimate the required traffic and test duration before launching an experiment based on your baseline conversion rate and minimum detectable effect.
* **Multi-Armed Bandit Allocator (`src/bandit.js`):** Dynamically shift traffic toward winning variations in real time (Thompson Sampling) to minimize lost conversions while testing.
* **Sequential Testing & Early Stopping (`src/sequential.js`):** Monitor live experiments safely and determine when to stop early without falling into traditional "peeking" pitfalls.
* **Interactive Visualizations (`src/charts.js`):** Render posterior probability distributions and conversion curves to visually compare variation overlap and confidence.
* **Built-in Math Verification (`tests/`):** Includes an in-browser unit test suite to verify the accuracy of all statistical distributions and mathematical functions.
* **Zero Setup Required:** Built entirely with vanilla HTML, CSS, and JavaScript—no Node.js, bundlers, or backend servers needed.

---

## 📁 Project Structure

```text
Bayesian AB Calculator/
├── index.html              # Main application interface
├── styles.css              # Styling and responsive layout
├── README.md               # Project documentation
├── src/
│   ├── app.js              # UI controller and event handling
│   ├── bayesian.js         # Core Bayesian A/B test calculations
│   ├── bandit.js           # Multi-Armed Bandit traffic allocation logic
│   ├── sequential.js       # Sequential testing & early stopping rules
│   ├── sampleSize.js       # Pre-test sample size & power estimation
│   ├── charts.js           # Data visualization and probability plotting
│   └── math.js             # Statistical distributions & helper functions
└── tests/
    ├── math-tests.html     # Browser runner for mathematical unit tests
    └── test-suite.js       # Automated test cases for math & stats accuracy
```

---

## 🚀 Getting Started

Because this project uses pure client-side web technologies, getting started takes seconds:

1. **Clone the repository:**
   ```bash
   git clone https://github.com/your-username/bayesian-ab-calculator.git
   cd bayesian-ab-calculator
   ```

2. **Run the application:**
   * **Option A (Direct):** Double-click `index.html` to open it directly in any modern web browser.
   * **Option B (Local Server):** Serve the folder using Python or VS Code Live Server for the best experience:
     ```bash
     python3 -m http.server 8000
     ```
     Then navigate to `http://localhost:8000` in your browser.

---

## 🧪 Running Tests

To verify that all underlying statistical functions (Beta distributions, gamma functions, credible intervals, etc.) are working accurately:

1. Open `tests/math-tests.html` in your web browser.
2. View the test output directly on the page to confirm all assertions pass.

---

## 💡 Use Cases

* **Conversion Rate Optimization (CRO):** Compare landing pages, checkout flows, and call-to-action buttons.
* **Marketing & Growth:** Evaluate email subject lines, ad creatives, and promotional offers.
* **Product Management:** Measure user engagement on new feature rollouts or UI changes.

---

## 🤝 Contributing

Contributions, issues, and feature requests are welcome! Feel free to fork the repository and submit a pull request.

1. Fork the project
2. Create your feature branch (`git checkout -b feature/AmazingFeature`)
3. Commit your changes (`git commit -m 'Add some AmazingFeature'`)
4. Push to the branch (`git push origin feature/AmazingFeature`)
5. Open a Pull Request

---
<div style="display:flex; gap:10px; flex-wrap:wrap;">
  <img src="assets/1.png" alt="Home Screen" width="400"/>
  <img src="assets/3.png" alt="Home Screen" width="400"/>
  <img src="assets/2.png" alt="Home Screen" width="400"/>
  <img src="assets/4.png" alt="Home Screen" width="400"/>
</div>

## 📄 License

This project is open-source and available under the [MIT License](LICENSE).